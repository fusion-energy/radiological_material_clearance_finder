"""Build the IAEA clearance limit set from GSR Part 3 Schedule I Table I.2.

    python tools/build_iaea.py

Table I.2 of IAEA General Safety Requirements Part 3 (2014) gives activity
concentrations in Bq/g for clearance of solid material. This is the table that
national regulations reference; RS-G-1.7, which carried an earlier form of these
values, has been superseded by GSG-17 and GSG-18, so it is not used here.

The IAEA publishes only PDFs, so this extracts the table with ``pdftotext
-layout``. The layout is regular: two Radionuclide and value column pairs per
page. Footnote markers are glued to the nuclide name, giving ``Sr-90a`` and
``Zn-69ma``, and thousands are separated by a space.

Extracting from a PDF is less certain than parsing XHTML, so the result is
checked against the EU BSS set, which carries the same values through a
machine-readable source.
"""
from __future__ import annotations

import argparse
import json
import re
import subprocess
import sys
import tempfile
import urllib.request
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _series import (  # noqa: E402
    series_members,
    series_progeny,
    series_short_lived_progeny,
)
from _tables import (  # noqa: E402
    Skipped,
    check_isomer_states,
    check_regulatory,
    read_nuclide,
    retrieved_date,
)
from _tables import fetch as fetch_text  # noqa: E402
from radiological_material_clearance_finder import nuclide as nuc  # noqa: E402

URL = "https://www-pub.iaea.org/MTCD/Publications/PDF/Pub1578_web-57265295.pdf"
DATA = Path(__file__).resolve().parents[1] / "crates" / "radiological-material-clearance-finder" / "data" / "limits"

LIVECHART_URL = "https://nds.iaea.org/relnsd/v1/data?fields=ground_states&nuclides=all"

TABLE_HEADING = "TABLE I.2. LEVELS FOR EXEMPTION OF BULK AMOUNTS OF"
NEXT_HEADING = "TABLE I.3."
NATURAL_HEADING = "TABLE I.3. LEVELS FOR CLEARANCE OF MATERIAL"
#: The heads of the chains Table I.3 names, "the uranium decay chain" and "the
#: thorium decay chain". Natural uranium is two chains, headed by U-238 and by
#: U-235, and Table I.2 leaves both out as being of natural origin, so reading
#: "the uranium decay chain" as U-238 alone would leave U-235, Pa-231 and
#: Ac-227 with no value in either table. RS-G-1.7, which these values come
#: from, gave the same 1 Bq/g to every radionuclide of natural origin but K-40.
NATURAL_SERIES = ("U238", "U235", "Th232")
#: The values Table I.3 gives, which the parse must reproduce. Held here so a
#: misread fails loudly, not so that they can stand in for the source.
EXPECTED_NATURAL = {"K40": 10.0, "chain": 1.0}

SKIPPED = Skipped("IAEA GSR Part 3 Table I.2")
PROGENY_HEADING = "Parent radionuclides, and their progeny"

#: The progeny footnote is laid out as two independent column pairs. This is the
#: character offset where the right pair starts.
_COLUMN_SPLIT = 51

_NUCLIDE_AT_START = re.compile(r"^([A-Z][a-z]?-\d{1,3}(?:[mn]\d?)?)\s+(.*)$")

# A nuclide followed by its value. The trailing [a-d] is a footnote marker, not
# part of the name, and is never a metastable state, which is m or n. The table
# prints thousands with a space, and a value printed without one has to be read
# whole: with nothing to stop it after three digits, "1000" matched as 100. The
# guards on either side keep a match from starting inside a longer word or
# ending inside a longer number.
_PAIR = re.compile(
    r"(?<![A-Za-z])([A-Z][a-z]?-\d{1,3}(?:[mn]\d?)?)([a-d])?\s+"
    r"((?:\d{1,3}(?:\s\d{3})+|\d+)(?:\.\d+)?)(?!\d)"
)


def fetch(url: str, destination: Path) -> None:
    request = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(request, timeout=300) as handle:
        destination.write_bytes(handle.read())


def to_text(pdf: Path) -> str:
    try:
        result = subprocess.run(
            ["pdftotext", "-layout", str(pdf), "-"],
            check=True, capture_output=True, text=True,
        )
    except FileNotFoundError:
        raise SystemExit(
            "pdftotext is not installed. It comes with poppler-utils and is "
            "needed because the IAEA publishes this table only as a PDF."
        ) from None
    return result.stdout


def parse_table(text: str) -> dict[str, float]:
    """Read Table I.2 out of the extracted text."""
    start = text.find(TABLE_HEADING)
    if start < 0:
        raise SystemExit("Table I.2 heading not found in the extracted text")
    end = text.find(NEXT_HEADING, start)
    section = text[start : end if end > 0 else len(text)]

    limits: dict[str, float] = {}
    for line in section.splitlines():
        for name_text, _footnote, value_text in _PAIR.findall(line):
            try:
                name, _marker = read_nuclide(name_text, SKIPPED)
            except nuc.NuclideNameError:
                continue
            value = float(value_text.replace(" ", ""))
            if name in limits and limits[name] != value:
                raise ValueError(
                    f"{name} read twice with different values, {limits[name]} and "
                    f"{value}, so the column layout was misread"
                )
            limits[name] = value
    check_regulatory(limits, "IAEA GSR Part 3 Table I.2")
    return limits


def parse_natural(
    text: str, livechart: str
) -> tuple[dict[str, float], dict[str, list[str]], dict[str, list[str]]]:
    """Read Table I.3 into limits and whole-chain progeny lists.

    Table I.3 gives clearance levels for radionuclides of natural origin: 10
    Bq/g for K-40 and 1 Bq/g for "each radionuclide in the uranium decay chain
    or the thorium decay chain". Each radionuclide is to be below the value;
    the chain is not a mixture whose fractions are added up, so ore with every
    member of the U-238 chain at 0.5 Bq/g is at half the value and not at
    seven times it. So the value is written twice, as the EU builder does for
    the same provision in the directive.

    As a whole-chain ``_sec`` row on the head, with the rest of the chain as
    its progeny, which is what applies to a chain in equilibrium: the head is
    charged once and accounts for its progeny. And as a plain row on each
    member, which is what applies to a member present without its head, and
    without which U-238, Th-232, Ra-226 and K-40 have no limit at all, so that
    natural material matches nothing, scores zero and reads as clearable.

    The chain row is prose, split over two lines with its value between them, so
    the value is taken as the only number between the K-40 row and the end of
    the table. The membership of each chain is walked from the IAEA decay mode
    table.

    A chain is not always whole, and a long lived member present without its
    head still has its short lived progeny with it at its own activity. Those
    are one test for the same reason, so each long lived member accounts for
    the progeny between it and the next long lived member.

    Returns:
        ``(limits, progeny, short_lived)``: the limits, with the whole-chain
        value under a ``_sec`` key, each head's progeny, and each long lived
        member's short lived progeny.
    """
    start = text.find(NATURAL_HEADING)
    if start < 0:
        raise SystemExit("Table I.3 heading not found in the extracted text")
    section = text[start : start + 1500]
    potassium = re.search(r"^\s*K-40\s+(\d+(?:\.\d+)?)\s*$", section, re.M)
    chain = re.search(
        r"uranium decay chain or\s*\n\s*(\d+(?:\.\d+)?)\s*\n\s*the thorium decay chain",
        section,
    )
    if not potassium or not chain:
        raise SystemExit(
            "Table I.3 no longer reads as a K-40 row followed by one value for the "
            "uranium and thorium decay chains, so its layout has changed"
        )
    found = {"K40": float(potassium.group(1)), "chain": float(chain.group(1))}
    if found != EXPECTED_NATURAL:
        raise SystemExit(
            f"Table I.3 was read as {found}, but this script was written against "
            f"{EXPECTED_NATURAL}. Check the source before changing the expected values."
        )

    limits = {"K40": found["K40"]}
    progeny = {}
    short_lived = {}
    for head in NATURAL_SERIES:
        members = series_members(livechart, head)
        if len(members) < 8:
            raise SystemExit(f"only {len(members)} members derived for the {head} chain")
        for member in members:
            limits[member] = found["chain"]
        limits[f"{head}_sec"] = found["chain"]
        progeny[head] = series_progeny(livechart, head)
        short_lived.update(series_short_lived_progeny(livechart, head))
    return limits, progeny, short_lived


def parse_progeny(text: str) -> dict[str, list[str]]:
    """Read the parent and progeny footnote that follows Table I.2.

    The footnote is set as two independent column pairs on the same physical
    lines, and a long progeny list wraps onto following lines that already carry
    unrelated rows in the other column. U-232's chain wraps across three lines
    that share them with Ru-103 and Ru-105. So the running parent is tracked per
    column; tracking it globally attaches the continuation nuclides to whichever
    row happened to be printed alongside.
    """
    start = text.find(PROGENY_HEADING)
    if start < 0:
        raise SystemExit("the parent and progeny footnote was not found")
    end = text.find(NEXT_HEADING, start)
    section = text[start : end if end > 0 else len(text)]

    progeny: dict[str, list[str]] = {}
    current = [None, None]
    for line in section.splitlines()[1:]:
        for column, fragment in enumerate((line[:_COLUMN_SPLIT], line[_COLUMN_SPLIT:])):
            stripped = fragment.strip()
            if not stripped:
                continue
            match = _NUCLIDE_AT_START.match(stripped)
            if match and _looks_like_nuclide_list(match.group(2)):
                try:
                    parent, _ = read_nuclide(match.group(1), SKIPPED)
                except nuc.NuclideNameError:
                    continue
                current[column] = parent
                progeny.setdefault(parent, [])
                _extend(progeny[parent], match.group(2))
            elif current[column] and _looks_like_nuclide_list(stripped):
                _extend(progeny[current[column]], stripped)
            else:
                # Prose, a page number or a heading. Whatever the running parent
                # was, its list has ended.
                current[column] = None
    return {k: v for k, v in progeny.items() if v}


def _looks_like_nuclide_list(text: str) -> bool:
    """Whether a fragment is nothing but nuclide names and separators."""
    text = text.strip()
    if not text:
        return False
    pieces = [p.strip() for p in text.split(",") if p.strip()]
    if not pieces:
        return False
    for piece in pieces:
        try:
            nuc.parse_regulatory(piece)
        except nuc.NuclideNameError:
            return False
    return True


def _extend(target: list[str], fragment: str) -> None:
    for piece in fragment.split(","):
        piece = piece.strip()
        if not piece:
            continue
        try:
            child, _ = read_nuclide(piece, SKIPPED)
        except nuc.NuclideNameError:
            continue
        if child not in target:
            target.append(child)


def cross_check(limits: dict[str, float]) -> str:
    """Compare against the EU BSS set, which holds the same values.

    Read from ``eu_bss.json`` in this checkout, which is what ``build_eu_bss.py``
    last wrote, and not from the installed package, whose copy is whatever was
    compiled into the wheel and may be older than the table being checked.
    """
    path = DATA / "eu_bss.json"
    if not path.exists():
        return "EU_BSS_clearance is not built, so no cross-check was possible."
    european = next(
        (s["limits"] for s in json.loads(path.read_text())["sets"]
         if s["name"] == "EU_BSS_clearance"),
        None,
    )
    if european is None:
        return "EU_BSS_clearance is not built, so no cross-check was possible."
    shared = set(limits) & set(european)
    differing = {
        name: (limits[name], european[name])
        for name in shared
        if abs(limits[name] - european[name]) > 1e-12 * max(limits[name], european[name])
    }
    print(f"cross-check against EU_BSS_clearance: {len(shared)} shared, "
          f"{len(differing)} differing")
    for name, (ours, theirs) in list(differing.items())[:10]:
        print(f"    {name}: IAEA {ours}, EU {theirs}")
    if differing:
        # The directive adopts these values, so a difference is a misread table
        # on one side or the other and not something to ship with a note.
        raise SystemExit(
            f"IAEA Table I.2 differs from EU_BSS_clearance for {len(differing)} of "
            f"{len(shared)} shared nuclides: {dict(sorted(differing.items()))}. Find "
            f"which table was misread before building either."
        )
    return (
        f"Verified identical to EU_BSS_clearance for all {len(shared)} nuclides in "
        f"common, which is the expected result since the EU directive adopts these "
        f"values."
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cached", type=Path, help="local copy of the PDF")
    parser.add_argument(
        "--livechart", type=Path, help="local IAEA Livechart CSV, else downloaded"
    )
    args = parser.parse_args()
    livechart = (
        args.livechart.read_text(errors="replace")
        if args.livechart
        else fetch_text(LIVECHART_URL, timeout=180)
    )

    with tempfile.TemporaryDirectory() as workdir:
        pdf = args.cached
        if pdf is None:
            pdf = Path(workdir) / "gsr3.pdf"
            fetch(URL, pdf)
        extracted = to_text(pdf)
        limits = parse_table(extracted)
        progeny = parse_progeny(extracted)
        natural, series, short_lived = parse_natural(extracted, livechart)

    if len(limits) < 200:
        raise SystemExit(f"only {len(limits)} nuclides parsed, expected around 257")

    # Compared before Table I.3 is merged in, so the agreement reported is
    # between the two published per-nuclide tables and not between two runs of
    # the same expansion.
    agreement = cross_check(limits)
    # A Table I.2 row is more specific than a whole-chain value, so it wins.
    clash = sorted(set(short_lived) & set(progeny))
    if clash:
        raise SystemExit(
            f"{clash} have a progeny row under Table I.2 and are also members of a "
            f"natural chain, so there are two lists to choose between"
        )
    progeny.update(short_lived)
    added = sorted(n for n in set(natural) - set(limits) if not n.endswith("_sec"))
    for name, value in natural.items():
        limits.setdefault(name, value)
    # The whole-chain value accounts for the progeny at the head's activity,
    # which is only true of a member the chain value is the limit for. One
    # with a stricter Table I.2 row of its own would be let off that row.
    for head, members in series.items():
        stricter = [m for m in members if limits[m] < limits[f"{head}_sec"]]
        if stricter:
            raise SystemExit(
                f"{stricter} of the {head} chain have a Table I.2 row stricter than "
                f"the chain value, which the whole-chain row would bypass"
            )
    for required in ("U238", "Th232", "Ra226", "Pb210", "Po210", "K40"):
        if required not in limits:
            raise SystemExit(f"{required} is missing after expanding Table I.3")
    sets = [
        {
            "name": "IAEA_GSR3_clearance",
            "label": "IAEA clearance of solid material",
            "jurisdiction": "IAEA",
            "units": "Bq/g",
            "limits": limits,
            "secular_equilibrium": progeny,
            "secular_equilibrium_sec": series,
            "threshold": 1.0,
            "source": "IAEA GSR Part 3 (2014), Schedule I, Tables I.2 and I.3",
            "url": URL,
            "retrieved": retrieved_date(
                DATA / "iaea.json", "IAEA_GSR3_clearance", downloaded=args.cached is None
            ),
            "notes": (
                "Levels for exemption of bulk amounts of solid material without "
                "further consideration, and for clearance of solid material without "
                "further consideration. Extracted from the IAEA PDF, which is the "
                "only form published. IAEA RS-G-1.7 carried an earlier form of these "
                "values and has been superseded by GSG-17 and GSG-18. " + agreement
                + " Table I.3 gives radionuclides of natural origin 10 Bq/g for K-40 "
                "and 1 Bq/g for each radionuclide in the uranium or the thorium decay "
                "chain. Each radionuclide is to be below the value, which is not a "
                "sum over the chain, so it is held as a whole-chain _sec row on the "
                "heads U-238, U-235 and Th-232, which accounts for the progeny in "
                "secular_equilibrium_sec when the chain is in equilibrium. Each "
                "member also carries the value as a plain row, which applies to a "
                "member present without its chain head or well above it. A long "
                "lived member, such as Ra-226, likewise accounts for its short lived "
                "progeny down to the next member longer lived than a year, which "
                "are added to secular_equilibrium. The "
                "uranium decay chain is read as both natural uranium chains, since "
                "Table I.2 leaves out U-235 and its progeny as it does U-238. The "
                "members are walked from the IAEA decay mode table, with Pa-234m "
                "as the "
                "only isomer. A Table I.2 row wins where a nuclide has both. The row "
                "printed as Nb-98 is keyed to Nb98_m1, the 51 minute state that name "
                "meant when the list was drawn up."
            ),
        }
    ]
    SKIPPED.report()
    check_isomer_states(limits, "IAEA_GSR3_clearance")
    print(f"  Table I.3 added {len(added)} natural nuclides: {added}")

    payload = {"_generated_by": "tools/build_iaea.py", "_url": URL, "sets": sets}
    (DATA / "iaea.json").write_text(json.dumps(payload, indent=1) + "\n")
    print(f"IAEA_GSR3_clearance  {len(limits)} limits, {len(progeny)} progeny parents")
    for parent in ("U232", "Zr97", "Cs137", "Pu244"):
        print(f"    {parent}: {progeny.get(parent)}")
    print(f"wrote {DATA / 'iaea.json'}")


if __name__ == "__main__":
    main()
