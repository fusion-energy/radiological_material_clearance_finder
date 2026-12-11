"""Derive the members of a natural decay series from IAEA decay mode data.

EU 2013/59 Annex VII Table A Part 2 and IAEA GSR Part 3 Table I.3 give one
value for a whole natural decay series rather than per nuclide, so applying
those values needs to know which nuclides are in the series. Rather than
hardcode a list, this walks the decay modes published by the IAEA Nuclear Data
Section, the same table ``build_decay_modes.py`` reads, so the membership is
derived from data with provenance and is regenerated with everything else.

Only alpha, beta and electron capture branches are followed, which is all a
natural series contains. Mass number never increases along any of them, so the
walk is bounded by construction.
"""
from __future__ import annotations

import csv
import io

from radiological_material_clearance_finder import nuclide as nuc

#: How each decay mode changes (proton number, neutron number).
_TRANSITIONS = {
    "A": (-2, -2),
    "B-": (1, -1),
    "B+": (-1, 1),
    "EC": (-1, 1),
    "2B-": (2, -2),
    "EC+B+": (-1, 1),
}

#: Branches rarer than this are not part of the series in any practical sense.
_MIN_BRANCH_PERCENT = 0.01


def _load(text: str) -> dict[tuple[int, int], dict]:
    """Index the Livechart ground state table by (proton number, neutron number)."""
    table: dict[tuple[int, int], dict] = {}
    for row in csv.DictReader(io.StringIO(text)):
        try:
            key = (int(row["z"]), int(row["n"]))
        except (KeyError, ValueError):
            continue
        table[key] = row
    return table


#: Isomers that belong to a natural series, by series head.
#:
#: The Livechart ground state table carries no isomers and records which
#: nuclide a decay produces but not which level of it, so the walk below cannot
#: find these. Th-234 decays almost entirely to Pa-234m and not to the Pa-234
#: ground state, and every regulation here that tabulates the progeny of U-238
#: (EPR 2016 Schedule 23 Table 3, IRR 2017 Schedule 7, StrlSchV Anlage 4
#: Tabelle 2) names Pa-234m among them. That is the only isomer any of them
#: names in either series.
SERIES_ISOMERS = {"U238": ("Pa234_m1",), "Th232": ()}


def series_members(text: str, head: str) -> list[str]:
    """Return every radionuclide reachable by decay from ``head``.

    Args:
        text: The Livechart ground state CSV.
        head: The series head, for example ``U238``.

    Returns:
        Canonical nuclide names, including the head, in sorted order. Stable end
        products are not included, since a limit on activity concentration
        cannot apply to them.
    """
    table = _load(text)
    by_symbol = {
        (row["symbol"].strip(), z + n): (z, n)
        for (z, n), row in table.items()
        for z, n in [(z, n)]
        if row.get("symbol")
    }
    symbol, mass, _ = nuc.parse(head)
    start = by_symbol.get((symbol, mass))
    if start is None:
        raise ValueError(f"{head} is not in the decay mode table")

    members: set[str] = set()
    stack = [start]
    seen: set[tuple[int, int]] = set()
    while stack:
        key = stack.pop()
        if key in seen:
            continue
        seen.add(key)
        row = table.get(key)
        if row is None:
            continue

        half_life = (row.get("half_life_sec") or "").strip()
        try:
            radioactive = float(half_life) > 0.0
        except ValueError:
            radioactive = False
        if not radioactive:
            # A stable end product carries no activity, so no limit applies.
            continue

        name = nuc.normalise(f"{row['symbol'].strip()}{key[0] + key[1]}")
        members.add(name)

        for index in (1, 2, 3):
            mode = (row.get(f"decay_{index}") or "").strip().upper()
            shift = _TRANSITIONS.get(mode)
            if shift is None:
                continue
            raw = (row.get(f"decay_{index}_%") or "").strip()
            try:
                if float(raw) < _MIN_BRANCH_PERCENT:
                    continue
            except ValueError:
                # A branch known to exist with no measured intensity still counts.
                pass
            stack.append((key[0] + shift[0], key[1] + shift[1]))

    # Isomers come from SERIES_ISOMERS and from nowhere else. An earlier
    # version added every isomer of every member that the installed package
    # knew, which gave Bi-210m, Bi-212m and Po-212m a 1 Bq/g limit that no
    # regulation states. Bi-210m is a 3 million year alpha emitter made by
    # activating bismuth and lead, not a member of a natural series, and the
    # German table gives it 0.1 Bq/g. A value the source does not give is not a
    # limit, so those are left without one and are reported as uncovered. It
    # also made the output depend on whichever wheel was installed.
    for isomer in SERIES_ISOMERS.get(head, ()):
        if isomer.split("_m")[0] not in members:
            raise ValueError(f"{isomer} is listed for the {head} series but its "
                             f"ground state was not reached by the walk")
        members.add(isomer)
    return sorted(members)


