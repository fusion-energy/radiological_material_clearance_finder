"""Build the EU and IAEA clearance limit sets from the consolidated BSS text.

    python tools/build_eu_bss.py

Annex VII Table A of Council Directive 2013/59/Euratom gives the activity
concentrations for exemption and clearance. Part 1 covers artificial
radionuclides in kBq/kg, which is numerically Bq/g, and Part 2 covers natural
ones. These are the values IAEA GSR Part 3 Schedule I Table I.2 carries, and
that the UK IRR 2017 and EPR 2016 tables transcribe, so this set doubles as a
cross-check on the others.

The EUR-Lex XHTML has two traps. The parent and progeny footnote table is
emitted inside the *same* ``<table>`` element as Table A Part 1, so its rows
look like data rows, and it is separated here by testing whether the second cell
is a number or a list of nuclides. Values use a comma decimal separator and a
non-breaking space for thousands.

The ``TXT/XML`` endpoint returns a CELLAR metadata notice rather than the legal
text, so the XHTML is the machine-readable source.
"""
from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _series import series_members  # noqa: E402
from _tables import fetch as _fetch  # noqa: E402
from _tables import (  # noqa: E402
    Skipped,
    check_isomer_states,
    check_regulatory,
    clean,
    parse_value,
    read_nuclide,
    retrieved_date,
)
from radiological_material_clearance_finder import nuclide as nuc  # noqa: E402

URL = "https://eur-lex.europa.eu/legal-content/EN/TXT/HTML/?uri=CELEX:02013L0059-20140117"
LIVECHART_URL = "https://nds.iaea.org/relnsd/v1/data?fields=ground_states&nuclides=all"

#: Table A Part 2 heads, with the value the directive gives each in kBq/kg,
#: which is numerically Bq/g.
NATURAL_SERIES = {"U238": 1.0, "Th232": 1.0}
#: Table A Part 2 also lists potassium-40 on its own rather than as a series.
POTASSIUM_40 = 10.0
DATA = Path(__file__).resolve().parents[1] / "crates" / "radiological-material-clearance-finder" / "data" / "limits"

_TABLE = re.compile(r"<table[^>]*>.*?</table>", re.S)
_ROW = re.compile(r"<tr[^>]*>(.*?)</tr>", re.S)
_CELL = re.compile(r"<t[dh][^>]*>(.*?)</t[dh]>", re.S)


SKIPPED = Skipped("EU BSS Annex VII Table A")


#: The same consolidated text from the Publications Office repository, which
#: serves a document by content negotiation. EUR-Lex answers automated clients
#: with an empty "202 Accepted" while it runs a browser check, which a CI runner
#: never passes, so this is what the weekly check actually reads.
CELLAR_URL = "http://publications.europa.eu/resource/celex/02013L0059-20140117"
CELLAR_HEADERS = {"Accept": "application/xhtml+xml, text/html", "Accept-Language": "eng"}


def fetch(url: str) -> str:
    """Fetch the directive, from EUR-Lex or else the Publications Office.

    Both serve the consolidated text of 17 January 2014. A response with no
    table in it is EUR-Lex declining the request, not the directive having lost
    its annex, and is never passed on to the parser as if it were.
    """
    problems = []
    for source, headers in ((url, None), (CELLAR_URL, CELLAR_HEADERS)):
        try:
            document = _fetch(source, timeout=180, headers=headers)
        except RuntimeError as error:
            problems.append(str(error))
            continue
        if "<table" in document:
            return document
        problems.append(f"{source} returned {len(document)} bytes and no table")
    raise RuntimeError("could not fetch the directive: " + "; ".join(problems))


def fetch_livechart(url: str) -> str:
    """Fetch the IAEA decay mode table."""
    return _fetch(url, timeout=180)


def table_rows(block: str) -> list[list[str]]:
    """Return the cleaned cells of each row in an HTML table block."""
    return [[clean(cell) for cell in _CELL.findall(row)] for row in _ROW.findall(block)]


def parse_table_a_part2(document: str, livechart: str) -> dict[str, float]:
    """Expand Annex VII Table A Part 2 into a per-nuclide limit.

    Part 2 gives one value for a whole natural series, "for naturally occurring
    radionuclides in solid materials in secular equilibrium with their progeny",
    so the value applies to each member rather than only to the series head.
    Without expanding it a material of natural uranium matches nothing in this
    set and scores an index of zero, which reads as clearable.

    The membership is walked from the IAEA decay mode table rather than written
    out here, so it is derived from published data and regenerates with it.
    """
    # Anchored to the Part 2 table itself. Searching the whole document instead
    # picks up the K-40 row of Table B, which is a total activity in Bq and uses
    # a different notation entirely.
    part2 = None
    for block in _TABLE.findall(document):
        candidate = table_rows(block)
        first_cells = [c[0].lower() for c in candidate if c]
        if any("series" in c for c in first_cells) and any(
            c.startswith("k-40") for c in first_cells
        ):
            part2 = candidate
            break
    if part2 is None:
        raise SystemExit("Annex VII Table A Part 2 not found in the source document")

    published = {}
    for cells in part2:
        if len(cells) < 2:
            continue
        label = cells[0].lower()
        for head in NATURAL_SERIES:
            symbol, mass, _ = nuc.parse(head)
            if f"{symbol.lower()}-{mass} series" in label and "natural" in label:
                value = parse_value(cells[1].split("kBq")[0], decimal_comma=True)
                if value is not None:
                    published[head] = value
        if label.startswith("k-40"):
            value = parse_value(cells[1].split("kBq")[0], decimal_comma=True)
            if value is not None:
                published["K40"] = value

    for head, expected in list(NATURAL_SERIES.items()) + [("K40", POTASSIUM_40)]:
        if published.get(head) != expected:
            raise SystemExit(
                f"Table A Part 2 gives {head} as {published.get(head)!r}, but this "
                f"script was written against {expected}. Check the source before "
                f"changing the expected value."
            )

    limits = {"K40": published["K40"]}
    for head, value in NATURAL_SERIES.items():
        members = series_members(livechart, head)
        if len(members) < 8:
            raise SystemExit(
                f"only {len(members)} members derived for the {head} series, which "
                f"is too few for a natural decay chain"
            )
        for member in members:
            limits[member] = value
    return limits


def find_table_a_part1(document: str) -> list[list[str]]:
    """The table holding Annex VII Table A Part 1, found by its header."""
    for block in _TABLE.findall(document):
        rows = table_rows(block)
        if not rows or len(rows[0]) < 2:
            continue
        header = " ".join(rows[0]).lower()
        if "radionuclide" in header and "activity concentration" in header:
            return rows
    raise SystemExit("Annex VII Table A Part 1 not found in the source document")


def split_limits_and_progeny(rows: list[list[str]]) -> tuple[dict, dict]:
    """Separate the limit rows from the parent and progeny rows.

    Both live in one HTML table. A limit row's second cell is a number; a
    progeny row's second cell is a list of nuclide names. Testing the cell
    rather than the row position keeps this working if the layout shifts.
    """
    limits: dict[str, float] = {}
    progeny: dict[str, list[str]] = {}
    unread: list[tuple[str, str]] = []

    for cells in rows:
        if len(cells) < 2:
            continue
        # Footnote markers render as an empty "()" after the name.
        name_text = re.sub(r"\(\s*\)", "", cells[0]).strip()
        try:
            name, _marker = read_nuclide(name_text, SKIPPED)
        except nuc.NuclideNameError:
            continue

        # A progeny row's second cell is a list of names, which holds digits
        # and so fails to parse as a value. That is expected and is told apart
        # below. What must not happen is a limit row whose value fails to parse
        # being taken for an empty progeny row and dropped.
        try:
            value = parse_value(cells[1], decimal_comma=True)
        except ValueError:
            value = None

        if value is not None:
            if name in limits and limits[name] != value:
                raise ValueError(f"{name} appears twice with different values")
            limits[name] = value
            continue

        children = []
        for piece in re.split(r"[,;]", cells[1]):
            piece = piece.strip()
            if not piece:
                continue
            try:
                child, _ = read_nuclide(piece)
            except nuc.NuclideNameError:
                children = []
                break
            if child not in children:
                children.append(child)
        if children:
            progeny[name] = children
        elif cells[1].strip():
            unread.append((cells[0], cells[1]))

    if unread:
        raise SystemExit(
            f"{len(unread)} row(s) of Table A Part 1 start with a nuclide but hold "
            f"neither a value nor a list of progeny that could be read, so a limit "
            f"would be dropped silently: {unread[:8]}"
        )

    check_regulatory(limits, "EU BSS Annex VII Table A Part 1")
    return limits, progeny


NOTES = (
    "Values are given in the directive as kBq/kg, which is numerically identical "
    "to Bq/g, and are the same values as IAEA GSR Part 3 (2014) Schedule I Table "
    "I.2, verified identical for all 257 nuclides in common. UK IRR 2017 Schedule "
    "7 Part 1 transcribes them and agrees for all but a handful, which "
    "tests/test_data_integrity.py lists. UK EPR 2016 Schedule 23 Table 2 is a "
    "separate derivation from a 10 microsievert per year dose criterion via "
    "Euratom RP 122 and is not expected to match. IAEA RS-G-1.7, which carried an "
    "earlier form of these values, has been superseded by GSG-17 and GSG-18."
)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cached", type=Path)
    parser.add_argument(
        "--livechart", type=Path, help="local IAEA Livechart CSV, else downloaded"
    )
    args = parser.parse_args()

    document = args.cached.read_text(encoding="utf-8", errors="replace") if args.cached else fetch(URL)
    livechart = (
        args.livechart.read_text(errors="replace")
        if args.livechart
        else fetch_livechart(LIVECHART_URL)
    )
    rows = find_table_a_part1(document)
    limits, progeny = split_limits_and_progeny(rows)

    # Part 1 values win where a nuclide appears in both, since an explicit row
    # is more specific than a whole-series value.
    natural = parse_table_a_part2(document, livechart)
    added = sorted(set(natural) - set(limits))
    for name, value in natural.items():
        limits.setdefault(name, value)
    for required in ("U238", "Th232", "Ra226", "Pb210", "Po210", "K40"):
        if required not in limits:
            raise SystemExit(f"{required} is missing after expanding Table A Part 2")

    if len(limits) < 250:
        raise SystemExit(
            f"only {len(limits)} limits parsed from Table A Part 1, which is far "
            f"short of the ~294 rows the table holds"
        )

    sets = [
        {
            "name": "EU_BSS_clearance",
            "label": "EU Basic Safety Standards exemption and clearance concentration",
            "jurisdiction": "EU",
            "units": "Bq/g",
            "limits": limits,
            "secular_equilibrium": progeny,
            "threshold": 1.0,
            "source": "Council Directive 2013/59/Euratom, Annex VII Table A Parts 1 and 2",
            "url": URL,
            "retrieved": retrieved_date(
                DATA / "eu_bss.json", "EU_BSS_clearance", downloaded=args.cached is None
            ),
            "notes": NOTES + (
                " Table A Part 2 gives one value for a whole natural series rather "
                "than per nuclide, so the U-238 and Th-232 series values of 1 Bq/g "
                "are expanded across their members, walked from the IAEA decay mode "
                "table. The only isomer counted as a member is Pa-234m, which Th-234 "
                "decays to and which the UK and German progeny tables name; other "
                "isomers of members, such as Bi-210m, are given no value by the "
                "directive and have none here. Where a nuclide also "
                "has an explicit Part 1 row, that row wins. Potassium-40 is listed on "
                "its own at 10 Bq/g. The row the directive prints as Nb-98 is keyed to "
                "Nb98_m1, the 51 minute state that name meant when the list was drawn "
                "up; the name now denotes a 2.86 second ground state."
            ),
        }
    ]
    SKIPPED.report()
    check_isomer_states(limits, "EU_BSS_clearance")

    payload = {"_generated_by": "tools/build_eu_bss.py", "_url": URL, "sets": sets}
    (DATA / "eu_bss.json").write_text(json.dumps(payload, indent=1) + "\n")
    print(f"EU_BSS_clearance  {len(limits)} limits, {len(progeny)} progeny parents")
    print(f"  Table A Part 2 added {len(added)} natural nuclides: {added}")
    print(f"wrote {DATA / 'eu_bss.json'}")


if __name__ == "__main__":
    main()
