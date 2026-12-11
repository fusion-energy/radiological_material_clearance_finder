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
SERIES_ISOMERS = {"U238": ("Pa234_m1",), "U235": (), "Th232": ()}


#: A member longer lived than this is one whose ingrowth sets the pace of the
#: series, and which can be present on its own: separated, leached or
#: deposited apart from what it grew from. Shorter lived members follow their
#: parent within months. One year is also the boundary the library uses to
#: decide whether a whole-chain value has been earned, and it reproduces the
#: progeny rows the UK tables publish for Ra-226, Ra-228, Th-228 and Pb-210.
LONG_LIVED_SECONDS = 365.25 * 86400.0


def _start(table: dict[tuple[int, int], dict], head: str) -> tuple[int, int]:
    """The (proton number, neutron number) of a nuclide in the table."""
    symbol, mass, _ = nuc.parse(head)
    for (z, n), row in table.items():
        if z + n == mass and (row.get("symbol") or "").strip() == symbol:
            return (z, n)
    raise ValueError(f"{head} is not in the decay mode table")


def _half_life(row: dict) -> float | None:
    """The half-life in seconds, or ``None`` for a stable nuclide."""
    try:
        value = float((row.get("half_life_sec") or "").strip())
    except ValueError:
        return None
    return value if value > 0.0 else None


def _daughters(key: tuple[int, int], row: dict) -> list[tuple[int, int]]:
    """Where the decay branches of one nuclide lead."""
    out = []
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
        out.append((key[0] + shift[0], key[1] + shift[1]))
    return out


def _walk(
    table: dict[tuple[int, int], dict], start: tuple[int, int], *, stop_at_long_lived: bool
) -> set[tuple[int, int]]:
    """Every radionuclide reachable by decay from ``start``, itself included.

    With ``stop_at_long_lived`` the walk does not pass through a long lived
    nuclide other than the start, and does not include it.
    """
    found: set[tuple[int, int]] = set()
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
        half_life = _half_life(row)
        if half_life is None:
            # A stable end product carries no activity, so no limit applies.
            continue
        if stop_at_long_lived and key != start and half_life > LONG_LIVED_SECONDS:
            continue
        found.add(key)
        stack.extend(_daughters(key, row))
    return found


def _name(table: dict[tuple[int, int], dict], key: tuple[int, int]) -> str:
    return nuc.normalise(f"{table[key]['symbol'].strip()}{key[0] + key[1]}")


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
    head = nuc.normalise(head)
    table = _load(text)
    members = {
        _name(table, key)
        for key in _walk(table, _start(table, head), stop_at_long_lived=False)
    }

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


def series_progeny(text: str, head: str) -> list[str]:
    """Return the members of a series other than its head.

    This is the daughter list of a whole chain "sec" value: what the head's
    limit accounts for when the series is in secular equilibrium. A regulation
    that gives one value for a series does not enumerate it, so the list is
    the same walk ``series_members`` does.
    """
    head = nuc.normalise(head)
    return [name for name in series_members(text, head) if name != head]


def series_short_lived_progeny(text: str, head: str) -> dict[str, list[str]]:
    """Return each long lived member's short lived progeny.

    A series is not always whole. Radium is leached and deposited without the
    uranium it grew from, and separated uranium carries none of its radium. The
    whole chain value on the head then accounts for nothing, but a long lived
    member that is present still has its short lived progeny with it, at its
    own activity, within months. Those are one test and not one per nuclide,
    for the same reason the whole series is: Ra-226 with Rn-222 down to Po-214
    at 0.5 Bq/g each is radium at 0.5 Bq/g.

    Args:
        text: The Livechart ground state CSV.
        head: The series head, for example ``U238``.

    Returns:
        A map from each member longer lived than ``LONG_LIVED_SECONDS`` to the
        members reached from it without passing through another such member,
        sorted. Members with no short lived progeny are left out.
    """
    head = nuc.normalise(head)
    table = _load(text)
    isomers = SERIES_ISOMERS.get(head, ())
    out: dict[str, list[str]] = {}
    for key in _walk(table, _start(table, head), stop_at_long_lived=False):
        if (_half_life(table[key]) or 0.0) <= LONG_LIVED_SECONDS:
            continue
        progeny = {
            _name(table, k)
            for k in _walk(table, key, stop_at_long_lived=True)
            if k != key
        }
        progeny.update(i for i in isomers if i.split("_m")[0] in progeny)
        if progeny:
            out[_name(table, key)] = sorted(progeny)
    return dict(sorted(out.items()))
