"""Build the German StrlSchV 2018 clearance limit sets from the official text.

    python tools/build_de_strlschv.py [--verify-against PATH]

Anlage 4 of the Strahlenschutzverordnung 2018 carries the clearance values
(Freigabewerte) for each release pathway in Tabelle 1, and the parent to
daughter list behind the "+" marker in Tabelle 2. Parsing the regulation
directly means the daughter handling is the regulation's own, with no depletion
chain and no half-life heuristic involved.

Tabelle 1 numbers the columns it calls Spalten, and a cell's index is its Spalte
minus one. The pathway to Spalte mapping below is the regulation's own numbering.

``--verify-against`` diffs the result against the transcription in
openmc-dev/openmc#3898, which is an independent reading of the same table.
"""
from __future__ import annotations

import argparse
import ast
import json
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _tables import fetch as _fetch  # noqa: E402
from _tables import (  # noqa: E402
    Skipped,
    check_isomer_states,
    check_regulatory,
    checkout_half_lives,
    parse_value,
    read_nuclide,
    retrieved_date,
    rows,
)
from radiological_material_clearance_finder import nuclide as nuc  # noqa: E402

URL = "https://www.gesetze-im-internet.de/strlschv_2018/anlage_4.html"
DATA = Path(__file__).resolve().parents[1] / "crates" / "radiological-material-clearance-finder" / "data" / "limits"
CITATION = "Strahlenschutzverordnung (StrlSchV) 2018, Anlage 4 Tabelle 1"

#: Pathway name to (Spalte, English label, the regulation's own column heading).
PATHWAYS = {
    "StrlSchV_unrestricted": (
        3,
        "Unrestricted clearance of solid and liquid substances",
        "Freigrenze, uneingeschraenkte Freigabe von festen u. fluessigen Stoffen in Bq/g",
    ),
    "StrlSchV_rubble": (
        6,
        "Building rubble, more than 1000 t per year",
        "Bauschutt von mehr als 1000 Mg/a in Bq/g",
    ),
    "StrlSchV_soil": (7, "Soil surfaces", "Bodenflaechen in Bq/g"),
    "StrlSchV_landfill_100": (
        8,
        "Landfill, site taking up to 100 t per year",
        "festen Stoffen bis zu 100 Mg/a zur Beseitigung auf Deponien in Bq/g",
    ),
    "StrlSchV_incineration_100": (
        9,
        "Incineration, plant taking up to 100 t per year",
        "Stoffen bis zu 100 Mg/a zur Beseitigung in Verbrennungsanlagen in Bq/g",
    ),
    "StrlSchV_landfill_1000": (
        10,
        "Landfill, site taking up to 1000 t per year",
        "festen Stoffen bis zu 1000 Mg/a zur Beseitigung auf Deponien in Bq/g",
    ),
    "StrlSchV_incineration_1000": (
        11,
        "Incineration, plant taking up to 1000 t per year",
        "Stoffen bis zu 1000 Mg/a zur Beseitigung in Verbrennungsanlagen in Bq/g",
    ),
    "StrlSchV_metal_recycling": (
        14,
        "Metal scrap for recycling",
        "Metallschrott zum Recycling in Bq/g",
    ),
}

#: Spalte 2, an exemption on total activity rather than concentration.
EXEMPTION_SPALTE = 2

PATHWAY_NOTE = (
    "Mg/a is Megagramm im Kalenderjahr, tonnes per calendar year, and refers to "
    "the annual mass of cleared material the receiving facility accepts, not to "
    "the mass of any one item. A lower annual throughput permits a higher "
    "specific activity, because the collective dose it can produce is smaller. "
    "Anlage 4 Tabelle 1 also tabulates a high activity source threshold in TBq "
    "(Spalte 4) and three surface contamination columns in Bq/cm2 (Spalte 5, and "
    "Spalten 12 and 13 for building surfaces), which this package does not model "
    "because it works from a bulk inventory rather than a surface."
)


#: First cells that read like a nuclide and are a chemical form of one, which
#: this package does not model: "C-11 Monoxid, Dioxid", "C-14 Monoxid, Dioxid"
#: and "S-35 Gas". The plain C-11, C-14 and S-35 rows are read.
SKIPPED = Skipped("StrlSchV Anlage 4", known=("Monoxid", "Dioxid", "Gas"))

#: Spalte 15, the half-life, is split over the last two cells: value and unit.
_HALF_LIFE = re.compile(r"^>?\s*([\d.,]+)\s*(?:E\s*([+-]?\d+))?\s*([smhda])$")
_UNIT_SECONDS = {"s": 1.0, "m": 60.0, "h": 3600.0, "d": 86400.0, "a": 365.25 * 86400.0}

#: Names re-keyed by `resolve_states`, from the name as parsed to the state the
#: row's own half-life identifies. Filled once per run from the source.
STATES: dict[str, str] = {}


def name_of(cell: str) -> tuple[str, str | None]:
    """Read a nuclide name and apply the state corrections in `STATES`."""
    name, marker = read_nuclide(cell, SKIPPED)
    return STATES.get(name, name), marker


def row_half_life(row: list[str]) -> float | None:
    """The half-life Tabelle 1 gives for a row, in seconds."""
    if len(row) < 3:
        return None
    match = _HALF_LIFE.match(f"{row[-2]} {row[-1]}".strip())
    if not match:
        return None
    value = float(match.group(1).replace(",", "."))
    return value * 10.0 ** int(match.group(2) or 0) * _UNIT_SECONDS[match.group(3)]


def resolve_states(table: list[list[str]]) -> dict[str, str]:
    """Use the table's own half-life column to pin down which state a row means.

    Tabelle 1 prints each nuclide's half-life, which settles what a name refers
    to independently of naming convention. It matters for the few pairs where
    the convention has changed since the nuclide list was drawn up: the table's
    "Rh-102" has a half-life of 2.9 years and its "Rh-102m" 207 days, the
    reverse of current evaluations, and its "Sb-128m" is the 9 hour state that
    is now the ground state. Keyed by name alone those limits land on the wrong
    state.

    A row is a candidate when its half-life disagrees with the named state by
    more than a factor of four and agrees with exactly one other state of the
    same nuclide to within a factor of two. A candidate is applied only when it
    is one half of a swap, both states being listed and each carrying the
    other's half-life, which is what a changed naming convention looks like and
    leaves nothing to interpretation. A one-sided candidate is printed and left
    alone: "Sb-128m" is printed with the 9 hour half-life of what is now the
    ground state, but Tabelle 2 names it as the daughter of the 59 minute
    Sn-128, which only the 10 minute isomer can be, so the row's half-life and
    its name cannot both be taken at face value. Anything else that disagrees is
    printed too, since an evaluation that has merely moved is not a naming
    problem.

    Returns:
        ``{name as parsed: name of the state the half-life identifies}``.
    """
    half_lives = checkout_half_lives()
    rekeyed: dict[str, str] = {}
    candidates: dict[str, str] = {}
    labels: dict[str, tuple] = {}
    one_sided = []
    unverified = []
    checked = 0
    for row in table:
        if not row:
            continue
        try:
            name, _ = read_nuclide(row[0])
        except nuc.NuclideNameError:
            continue
        published = row_half_life(row)
        if published is None:
            continue
        checked += 1
        ours = half_lives.get(name)
        if ours is not None and 0.25 <= ours / published <= 4.0:
            continue
        base = name.split("_m")[0]
        matches = [
            state for state in (base, f"{base}_m1", f"{base}_m2")
            if state != name and state in half_lives
            and 0.5 <= half_lives[state] / published <= 2.0
        ]
        if len(matches) == 1:
            candidates[name] = matches[0]
            labels[name] = (row[0], published, ours)
        else:
            unverified.append((row[0], published, ours))
    for name, target in candidates.items():
        if candidates.get(target) == name:
            rekeyed[name] = target
        else:
            label, published, ours = labels[name]
            one_sided.append((label, target, published, ours))
    if checked < 700:
        raise SystemExit(
            f"only {checked} rows of Tabelle 1 carried a readable half-life in "
            f"Spalte 15, so the state check did not run on most of the table"
        )
    print(f"Spalte 15 half-lives checked for {checked} rows, {len(rekeyed)} re-keyed "
          f"to the state the half-life identifies: {rekeyed}")
    for label, target, published, ours in one_sided:
        print(f"    {label}: the table gives {published:.3g} s, which is {target} and "
              f"not the state named ({'no half-life' if ours is None else f'{ours:.3g} s'}). "
              f"Not a swap, so left as named; check it against the source.")
    for label, published, ours in unverified:
        print(f"    {label}: the table gives {published:.3g} s, the decay data "
              f"{'nothing' if ours is None else f'{ours:.3g} s'}, and no other state matches")
    return rekeyed


#: gesetze-im-internet.de serves ISO-8859-1, and decoding it as UTF-8 fails on
#: the first umlaut, which appears in the column headings this script matches on.
ENCODING = "iso-8859-1"


def fetch(url: str) -> str:
    """Fetch the source, retrying on the transient failures CI runners see."""
    return _fetch(url, encoding=ENCODING)


def find_tables(document: str) -> tuple[list[list[str]], list[list[str]]]:
    """Return Tabelle 1 and Tabelle 2 as row lists, identified by their headers."""
    tables = [rows(block) for block in re.findall(r"<table.*?</table>", document, re.S)]
    main = daughters = None
    for table in tables:
        header = " ".join(table[0]) if table else ""
        if table and table[0] and table[0][0].strip() == "Radionuklid":
            main = table
        elif "Mutternuklid" in header and "Tochternuklide" in header:
            daughters = table
    if main is None or daughters is None:
        raise SystemExit(
            "could not find Tabelle 1 and Tabelle 2 by their headers in the source"
        )
    return main, daughters


def check_column_headings(table: list[list[str]]) -> None:
    """Confirm each Spalte still carries the heading this script expects.

    The row count floor catches a column that has gone empty, but not the more
    likely drift: a column inserted or removed upstream, which shifts every
    later Spalte by one and yields a full, plausible, entirely wrong table.

    The headings are the only thing tying a column index to its meaning, so this
    checks the heading AT each Spalte rather than merely that it appears
    somewhere in the header. The header is split across two rows: the first
    carries Spalten 1 to 5, and the second carries 6 onwards under the
    "spezifische Freigabe von" span.

    Umlauts are folded, because the strings in PATHWAYS are ASCII while the
    source is ISO-8859-1.
    """
    def fold(text: str) -> str:
        return (
            text.replace("\u00e4", "ae").replace("\u00f6", "oe")
            .replace("\u00fc", "ue").replace("\u00df", "ss")
        )

    if len(table) < 2:
        raise SystemExit("the header rows are missing from Tabelle 1")
    first, second = table[0], table[1]
    headings: dict[int, str] = {}
    for index, cell in enumerate(first[:5]):
        headings[index + 1] = fold(cell)
    for index, cell in enumerate(second):
        headings[index + 6] = fold(cell)

    problems = []
    for name, (spalte, _label, german) in PATHWAYS.items():
        found = headings.get(spalte, "")
        # The stored heading is the full published one; compare on a distinctive
        # leading fragment, since the cell can be wrapped or abbreviated.
        fragment = german.split(" in Bq")[0][:38]
        if fragment not in found:
            problems.append(
                f"Spalte {spalte} ({name}): expected a heading starting "
                f"{fragment!r}, found {found[:60]!r}"
            )
    if problems:
        raise SystemExit(
            "the published column headings no longer line up with the Spalte "
            "mapping this script uses, so the columns have shifted and every "
            "value would be read from the wrong one:\n  " + "\n  ".join(problems)
        )


def check_column_numbering(table: list[list[str]]) -> None:
    """Confirm the Spalte numbering row is where the column mapping assumes."""
    for row in table[:6]:
        if row[:4] == ["1", "2", "3", "4"]:
            return
    raise SystemExit(
        "the Spalte numbering row was not found, so the column mapping cannot be "
        "trusted. The source layout has changed."
    )


def parse_limits(table: list[list[str]], spalte: int, label: str) -> tuple[dict, dict]:
    """Read one Spalte of Tabelle 1, keyed by nuclide.

    Three nuclides are listed twice, once plain and once marked "+": Th-232 is
    10 Bq/g plain and 0.01 Bq/g marked in Spalte 3, while Zr-97 and Pb-212 carry
    the same value either way. Both are kept. The plain value is the limit, and
    the marked value is returned separately so it can be applied only when the
    parent's daughters are actually present, which is what the marker means.

    Returns:
        ``(limits, equilibrium_limits)`` keyed by nuclide.
    """
    column = spalte - 1
    limits: dict[str, float] = {}
    markers: dict[str, str | None] = {}
    alternatives: dict[str, float] = {}

    for row in table:
        if not row or len(row) <= column:
            continue
        try:
            name, marker = name_of(row[0])
        except nuc.NuclideNameError:
            continue
        value = parse_value(row[column])
        if value is None:
            continue
        if name not in limits:
            limits[name], markers[name] = value, marker
            continue
        if limits[name] == value:
            continue
        if marker == "+" and markers[name] is None:
            alternatives[name] = value
        elif markers[name] == "+" and marker is None:
            alternatives[name] = limits[name]
            limits[name], markers[name] = value, marker
        else:
            raise ValueError(
                f"{label}: {name} appears twice with values {limits[name]} and "
                f"{value}, markers {markers[name]!r} and {marker!r}"
            )
    check_regulatory(limits, label)
    return limits, alternatives


def parse_daughters(table: list[list[str]]) -> dict[str, list[str]]:
    """Read Tabelle 2, Mutternuklid to Tochternuklide."""
    out: dict[str, list[str]] = {}
    for row in table:
        if len(row) < 2:
            continue
        try:
            parent, _ = name_of(row[0])
        except nuc.NuclideNameError:
            continue
        names = []
        for piece in re.split(r"[,;]", row[1]):
            piece = piece.strip()
            if not piece:
                continue
            try:
                child, _ = name_of(piece)
            except nuc.NuclideNameError:
                continue
            if child not in names:
                names.append(child)
        if names:
            out[parent] = names
    return out


def check_markers_have_daughters(table: list[list[str]], daughters: dict) -> None:
    missing = []
    for row in table:
        if not row:
            continue
        try:
            name, marker = name_of(row[0])
        except nuc.NuclideNameError:
            continue
        if marker == "+" and name not in daughters:
            missing.append(row[0])
    if missing:
        raise ValueError(
            f"{len(missing)} nuclide(s) marked '+' in Tabelle 1 have no row in "
            f"Tabelle 2: {missing[:8]}"
        )


def verify_against_pr(path: Path, built: dict[str, dict[str, float]]) -> None:
    """Diff the parsed tables against the transcription in openmc PR #3898."""
    text = path.read_text()
    print("\nverifying against", path)
    for name, limits in built.items():
        start = text.find(f"== '{name}'")
        if start < 0:
            continue
        end = text.find("units = 'Bq/g'", start)
        block = text[start:end]
        literal = block[block.find("{") : block.rfind("}") + 1]
        theirs = {nuc.normalise(k): v for k, v in ast.literal_eval(literal).items()}
        only_ours = sorted(set(limits) - set(theirs))
        only_theirs = sorted(set(theirs) - set(limits))
        differing = sorted(
            k for k in set(limits) & set(theirs)
            if abs(limits[k] - theirs[k]) > 1e-12 * max(abs(limits[k]), abs(theirs[k]))
        )
        status = "identical" if not (only_ours or only_theirs or differing) else "DIFFERS"
        print(f"  {name:28} ours {len(limits):4}  PR {len(theirs):4}  {status}")
        if only_ours:
            print(f"      only in ours ({len(only_ours)}): {only_ours[:10]}")
        if only_theirs:
            print(f"      only in PR   ({len(only_theirs)}): {only_theirs[:10]}")
        if differing:
            print(f"      differing values: "
                  f"{[(k, limits[k], theirs[k]) for k in differing[:6]]}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cached", type=Path)
    parser.add_argument("--verify-against", type=Path, help="_waste_pr3898.py to diff against")
    args = parser.parse_args()

    document = args.cached.read_text(encoding=ENCODING) if args.cached else fetch(URL)
    main_table, daughter_table = find_tables(document)
    check_column_numbering(main_table)
    check_column_headings(main_table)
    STATES.update(resolve_states(main_table))

    def retrieved(name: str) -> str:
        return retrieved_date(DATA / "de_strlschv.json", name, downloaded=args.cached is None)

    state_note = (
        " Tabelle 1 prints each nuclide's half-life, and where that identifies a "
        "different state from the one the name now denotes the limit is keyed to "
        "the state the half-life identifies: "
        + ", ".join(f"{old} as printed is {new}" for old, new in sorted(STATES.items()))
        + "."
        if STATES
        else ""
    )

    daughters = parse_daughters(daughter_table)
    check_markers_have_daughters(main_table, daughters)

    built: dict[str, dict[str, float]] = {}
    sets = []
    for name, (spalte, label, german) in PATHWAYS.items():
        limits, alternatives = parse_limits(main_table, spalte, name)
        # An empty or nearly empty column means the Spalte mapping has drifted,
        # which would ship a limit set that gives every material an index of
        # zero and so reports it clearable. The smallest real column, Spalte 7
        # for soil surfaces, holds 113 rows.
        if len(limits) < 100:
            raise SystemExit(
                f"{name}: only {len(limits)} limits parsed from Spalte {spalte}, "
                f"which is far short of the smallest real column. The column "
                f"mapping no longer matches the published table."
            )
        built[name] = limits
        sets.append(
            {
                "name": name,
                "label": label,
                "jurisdiction": "Germany",
                "units": "Bq/g",
                "limits": limits,
                "limits_secular_equilibrium": alternatives,
                "secular_equilibrium": daughters,
                "threshold": 1.0,
                "source": f"{CITATION}, Spalte {spalte}",
                "url": URL,
                "retrieved": retrieved(name),
                "notes": f"German column heading: {german}. {PATHWAY_NOTE}{state_note}",
            }
        )
        print(f"{name:28} Spalte {spalte:2}  {len(limits):4} limits")

    exemption, exemption_alt = parse_limits(main_table, EXEMPTION_SPALTE, "StrlSchV_exemption_activity")
    sets.append(
        {
            "name": "StrlSchV_exemption_activity",
            "label": "German exemption limit on total activity (Freigrenze in Bq)",
            "jurisdiction": "Germany",
            "units": "Bq",
            "limits": exemption,
            "limits_secular_equilibrium": exemption_alt,
            "secular_equilibrium": daughters,
            "threshold": 1.0,
            "source": f"{CITATION}, Spalte {EXEMPTION_SPALTE}",
            "url": URL,
            "retrieved": retrieved("StrlSchV_exemption_activity"),
            "notes": (
                "A limit on total activity rather than concentration, so the "
                "material needs an absolute mass or volume for this to be "
                "evaluated. The regulation applies the exemption when either this "
                "or the Spalte 3 concentration limit is met." + state_note
            ),
        }
    )
    print(f"{'StrlSchV_exemption_activity':28} Spalte {EXEMPTION_SPALTE:2}  {len(exemption):4} limits")
    print(f"Tabelle 2: {len(daughters)} parent nuclides")

    SKIPPED.report()
    for entry in sets:
        check_isomer_states(entry["limits"], entry["name"])

    payload = {"_generated_by": "tools/build_de_strlschv.py", "_url": URL, "sets": sets}
    (DATA / "de_strlschv.json").write_text(json.dumps(payload, indent=1, ensure_ascii=False) + "\n")
    print(f"wrote {DATA / 'de_strlschv.json'}")

    if args.verify_against:
        verify_against_pr(args.verify_against, built)


if __name__ == "__main__":
    main()
