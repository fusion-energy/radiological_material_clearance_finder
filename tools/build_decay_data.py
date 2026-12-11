"""Regenerate the vendored half-life and atomic mass tables.

    python tools/build_decay_data.py

Atomic masses come from AME2020, parsed from ``mass_1.mas20.txt``. The copy in
an OpenMC checkout is byte-identical to the IAEA AMDC original (md5
6d28b75833cf53c7cc230223f63da6f6), and the file is downloaded from AMDC when no
local copy is given.

Half-lives are the ENDF/B-VIII.0 decay sublibrary values. Deriving them from the
ENDF files directly means downloading the whole sublibrary, so this reads
OpenMC's ``half_life.json``, which is that derivation and is MIT licensed. The
provenance is recorded in the output so the indirection is visible rather than
implied.

ENDF/B-VIII.0 evaluates fewer nuclides than AME2020 gives a mass, and the
library reads a nuclide with a mass and no half-life as stable. So the gap is
closed from the IAEA Livechart ground state table, in three ways, each recorded
in the output:

* a nuclide Livechart gives a measured half-life takes it (``gap_filled``);
* a nuclide that is radioactive but has no measured half-life, because
  Livechart gives only a limit, gives nothing, or does not list it, is named in
  ``unmeasured`` and the library refuses to call it stable;
* what is left must be a nuclide Livechart calls stable, or one with a natural
  isotopic abundance that ENDF/B-VIII.0 treats as stable, and the build stops
  if it is not.

No ENDF value is changed by any of this. The only values that depart from
ENDF/B-VIII.0 are the ones in ``OVERRIDES``.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import math
import urllib.request
from pathlib import Path

from _tables import portable_origin

from radiological_material_clearance_finder import nuclide as nuc  # noqa: E402

AME2020_URL = "https://www-nds.iaea.org/amdc/ame2020/mass_1.mas20.txt"
AME2020_MD5 = "6d28b75833cf53c7cc230223f63da6f6"
LIVECHART_URL = "https://nds.iaea.org/relnsd/v1/data?fields=ground_states&nuclides=all"
ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "crates" / "radiological-material-clearance-finder" / "data"
STABLE_LIST = ROOT / "tests" / "data" / "stable_nuclides.json"

#: Half-lives that replace the ENDF/B-VIII.0 value, applied after it. Each needs
#: a reason a reader can check, and the build stops unless the value agrees
#: with the Livechart table, so an entry cannot drift from its reference.
OVERRIDES = {
    "Fe60": {
        "half_life_s": 2.62e6 * 365.2422 * 86400.0,
        "value": "2.62(4)e6 y",
        "reference": (
            "Rugel et al., Phys. Rev. Lett. 103, 072502 (2009), "
            "doi:10.1103/PhysRevLett.103.072502, as adopted by NUBASE2020 "
            "(Kondev et al., Chinese Physics C 45, 030001 (2021)) and ENSDF"
        ),
        "reason": (
            "ENDF/B-VIII.0 carries the 1.5e6 y of Kutschera et al. (1984), which "
            "later measurements superseded. With it, an activity derived from an "
            "atom count is 1.75 times too high."
        ),
    },
}

# The file documents its own Fortran format on header line 21. These are the
# zero-based slices that format implies.
_SLICE_Z = slice(9, 14)
_SLICE_A = slice(14, 19)
_SLICE_SYMBOL = slice(20, 23)
_SLICE_MASS_INT = slice(106, 109)
_SLICE_MASS_FRAC = slice(110, 123)
_HEADER_LINES = 36


def parse_ame2020(text: str) -> dict[str, float]:
    """Return {canonical nuclide name: relative atomic mass in u}.

    Estimated (non-experimental) masses are included. AME2020 flags them by
    writing ``#`` in place of the decimal point, which raises in ``float()``,
    so the point is restored before conversion.
    """
    masses: dict[str, float] = {}
    for line in text.splitlines()[_HEADER_LINES:]:
        if not line.strip():
            continue
        symbol = line[_SLICE_SYMBOL].strip()
        if symbol == "n":
            # The free neutron is not a nuclide anyone clears.
            continue
        mass_number = int(line[_SLICE_A])
        integer_part = line[_SLICE_MASS_INT].strip()
        fractional = line[_SLICE_MASS_FRAC].replace("#", ".").strip()
        mass_u = float(integer_part) + 1e-6 * float(fractional)
        name = nuc.normalise(f"{symbol}{mass_number}")
        masses[name] = mass_u
    return masses


def add_metastable_masses(masses: dict[str, float], half_lives: dict[str, float]) -> None:
    """Give each metastable state the mass of its ground state.

    AME2020 tabulates ground states. An isomer's excitation energy is at most a
    few MeV, which is under 1e-5 of the mass of even a light nuclide, so using
    the ground state mass is far below the precision that matters for a mass
    denominator. Without this, every metastable nuclide would be missing a mass
    and would be silently absent from the total mass of a material.
    """
    for name in half_lives:
        if "_m" not in name:
            continue
        ground = name.split("_m")[0]
        if ground in masses and name not in masses:
            masses[name] = masses[ground]


def load_half_lives(path: Path) -> dict[str, float]:
    """Return {canonical nuclide name: half-life in seconds} from OpenMC's JSON."""
    raw = json.loads(path.read_text())
    out: dict[str, float] = {}
    for key, seconds in raw.items():
        if seconds is None:
            continue
        try:
            name = nuc.normalise(key)
        except nuc.NuclideNameError:
            continue
        out[name] = float(seconds)
    return out


def parse_livechart(text: str) -> dict[str, dict]:
    """Return {canonical nuclide name: what the Livechart table says of it}.

    Each value has ``kind``, one of ``stable``, ``measured``, ``limit`` and
    ``none``, with ``seconds`` for the two that carry a number, and
    ``abundant``, whether the nuclide has a natural isotopic abundance.

    A half-life given with ``GT``, ``GE`` or ``LT`` is a bound and not a
    measurement. Most are the 160 to 640 ns flight time of a fragment
    separator, which says a nuclide lived long enough to be seen and nothing
    about how long it lives, so they are kept apart from measured values.
    """
    out: dict[str, dict] = {}
    for row in csv.DictReader(io.StringIO(text)):
        symbol = (row.get("symbol") or "").strip()
        if not symbol or symbol == "n":
            continue
        try:
            name = nuc.normalise(f"{symbol}{int(row['z']) + int(row['n'])}")
        except (ValueError, KeyError, nuc.NuclideNameError):
            continue
        entry: dict = {"abundant": bool((row.get("abundance") or "").strip())}
        try:
            seconds = float((row.get("half_life_sec") or "").strip())
        except ValueError:
            seconds = math.nan
        if (row.get("half_life") or "").strip().upper() == "STABLE":
            entry["kind"] = "stable"
        elif not (math.isfinite(seconds) and seconds > 0.0):
            entry["kind"] = "none"
        elif (row.get("operator_hl") or "").strip().upper() in ("", "AP"):
            entry.update(kind="measured", seconds=seconds)
        else:
            entry.update(kind="limit", seconds=seconds)
        out[name] = entry
    return out


def close_gap(
    masses: dict[str, float], half_lives: dict[str, float], livechart: dict[str, dict]
) -> tuple[dict[str, float], list[str], list[str], list[str]]:
    """Sort every nuclide with a mass and no ENDF half-life into what it is.

    Returns:
        ``(filled, unmeasured, stable, observationally_stable)``. ``filled``
        maps a nuclide to its measured Livechart half-life in seconds.
        ``unmeasured`` lists radioactive nuclides with no measured half-life.
        ``stable`` lists the nuclides Livechart calls stable, and
        ``observationally_stable`` those with a natural abundance that
        Livechart gives a half-life or a bound and ENDF/B-VIII.0 treats as
        stable, such as Xe-136 and Te-130. Those keep the ENDF treatment: the
        longest lived of them has an activity far below anything a limit could
        notice, and making them radioactive would report them as nuclides no
        limit set covers.
    """
    filled: dict[str, float] = {}
    unmeasured: list[str] = []
    stable: list[str] = []
    observationally_stable: list[str] = []
    for name in sorted(set(masses) - set(half_lives)):
        entry = livechart.get(name)
        if entry is None:
            unmeasured.append(name)
        elif entry["kind"] == "stable":
            stable.append(name)
        elif entry["abundant"]:
            observationally_stable.append(name)
        elif entry["kind"] == "measured":
            filled[name] = entry["seconds"]
        else:
            unmeasured.append(name)
    return filled, unmeasured, stable, observationally_stable


def apply_overrides(half_lives: dict[str, float], livechart: dict[str, dict]) -> dict[str, dict]:
    """Replace the ENDF values named in ``OVERRIDES`` and return a record of it."""
    record: dict[str, dict] = {}
    for name, override in OVERRIDES.items():
        value = override["half_life_s"]
        entry = livechart.get(name, {})
        if entry.get("kind") != "measured" or abs(entry["seconds"] / value - 1.0) > 1e-5:
            raise SystemExit(
                f"the override for {name} is {value:.6g} s, but the Livechart table "
                f"has {entry.get('seconds')}. Check the reference before changing either."
            )
        record[name] = {
            "half_life_s": value,
            "endf_b8_0_half_life_s": half_lives[name],
            "value": override["value"],
            "reference": override["reference"],
            "reason": override["reason"],
        }
        half_lives[name] = value
    return record


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ame", type=Path, help="local mass_1.mas20.txt, else downloaded")
    parser.add_argument(
        "--livechart", type=Path, help="local Livechart ground state CSV, else downloaded"
    )
    parser.add_argument(
        "--half-life-json",
        type=Path,
        default=Path.home() / "openmc" / "openmc" / "data" / "half_life.json",
        help="OpenMC's half_life.json (ENDF/B-VIII.0 derived)",
    )
    args = parser.parse_args()

    if args.ame is not None:
        ame_bytes = args.ame.read_bytes()
        ame_origin = portable_origin(args.ame)
    else:
        request = urllib.request.Request(AME2020_URL, headers={"User-Agent": "Mozilla/5.0"})
        with urllib.request.urlopen(request, timeout=120) as handle:
            ame_bytes = handle.read()
        ame_origin = AME2020_URL
    # The docstring's claim that any copy is the AMDC original is only true if
    # it is checked. The slices below are column offsets, so a file with a
    # different layout parses without error into different masses.
    digest = hashlib.md5(ame_bytes).hexdigest()
    if digest != AME2020_MD5:
        raise SystemExit(
            f"{ame_origin} has md5 {digest}, not the {AME2020_MD5} of the AME2020 "
            f"mass_1.mas20.txt this script was written against. Check what the file "
            f"is before changing the expected digest."
        )
    ame_text = ame_bytes.decode("utf-8", errors="replace")

    masses = parse_ame2020(ame_text)

    if not args.half_life_json.exists():
        raise SystemExit(
            f"half-life source not found at {args.half_life_json}. Pass "
            f"--half-life-json pointing at an OpenMC checkout's "
            f"openmc/data/half_life.json"
        )
    half_lives = load_half_lives(args.half_life_json)
    endf_count = len(half_lives)

    if args.livechart is not None:
        livechart_text = args.livechart.read_text(errors="replace")
    else:
        request = urllib.request.Request(LIVECHART_URL, headers={"User-Agent": "Mozilla/5.0"})
        with urllib.request.urlopen(request, timeout=180) as handle:
            livechart_text = handle.read().decode("utf-8", errors="replace")
    livechart = parse_livechart(livechart_text)
    if len(livechart) < 3000:
        raise SystemExit(f"only {len(livechart)} nuclides in the Livechart table")
    retrieved = {row.get("Extraction_date") for row in csv.DictReader(io.StringIO(livechart_text))}
    retrieved.discard(None)
    livechart_retrieved = max(retrieved) if retrieved else ""

    filled, unmeasured, stable, observationally_stable = close_gap(masses, half_lives, livechart)
    overrides = apply_overrides(half_lives, livechart)
    half_lives.update(filled)
    add_metastable_masses(masses, half_lives)

    _write(
        DATA / "atomic_mass.json",
        {
            "_source": "AME2020 atomic mass evaluation",
            "_url": AME2020_URL,
            "_origin": ame_origin,
            "_reference": "Wang et al., Chinese Physics C 45, 030003 (2021), doi:10.1088/1674-1137/abddaf",
            "_note": "Relative atomic masses in u. Metastable states take their ground state mass, which is accurate to better than 1e-5.",
            "values": dict(sorted(masses.items())),
        },
    )
    _write(
        DATA / "half_life.json",
        {
            "_source": "ENDF/B-VIII.0 decay sublibrary, via OpenMC openmc/data/half_life.json (MIT)",
            "_url": "https://www.nndc.bnl.gov/endf-b8.0/download.html",
            "_origin": portable_origin(args.half_life_json),
            "_gap_source": (
                "IAEA Nuclear Data Section, Livechart ground state table (ENSDF), for "
                "nuclides with an AME2020 mass that ENDF/B-VIII.0 does not evaluate"
            ),
            "_gap_url": LIVECHART_URL,
            "_gap_extraction_date": livechart_retrieved,
            "_note": (
                f"Half-lives in seconds. {endf_count} are ENDF/B-VIII.0 values, of which "
                f"{len(overrides)} is replaced as recorded in _overrides. The "
                f"{len(filled)} nuclides named in gap_filled have an AME2020 mass and no "
                "ENDF/B-VIII.0 evaluation, and take the measured half-life of the "
                f"Livechart table. The {len(unmeasured)} named in unmeasured are "
                "radioactive with no measured half-life: Livechart gives only a bound, "
                "gives none, or does not list the nuclide. They have no entry in values, "
                "and the library reports them as lacking decay data instead of treating "
                "them as stable. A nuclide with a mass that is in neither values nor "
                "unmeasured is stable."
            ),
            "_overrides": overrides,
            "gap_filled": sorted(filled),
            "unmeasured": unmeasured,
            "values": dict(sorted(half_lives.items())),
        },
    )
    STABLE_LIST.write_text(
        json.dumps(
            {
                "_source": (
                    "IAEA Nuclear Data Section, Livechart ground state table, written by "
                    "tools/build_decay_data.py"
                ),
                "_url": LIVECHART_URL,
                "_extraction_date": livechart_retrieved,
                "_note": (
                    "The nuclides with an AME2020 mass that the vendored decay data "
                    "treats as stable. stable is every one Livechart marks STABLE. "
                    "observationally_stable is every one with a natural isotopic "
                    "abundance that Livechart gives a half-life or a lower bound and "
                    "ENDF/B-VIII.0 does not evaluate as radioactive."
                ),
                "stable": stable,
                "observationally_stable": observationally_stable,
            },
            indent=1,
        )
        + "\n"
    )
    print(f"atomic_mass.json: {len(masses)} nuclides")
    print(f"half_life.json:   {len(half_lives)} nuclides, {endf_count} from ENDF/B-VIII.0, "
          f"{len(filled)} from Livechart, {len(overrides)} overridden")
    print(f"                  {len(unmeasured)} radioactive with no measured half-life")
    print(f"stable:           {len(stable)} stable, {len(observationally_stable)} "
          f"observationally stable")


def _write(path: Path, payload: dict) -> None:
    path.write_text(json.dumps(payload, indent=1, sort_keys=False) + "\n")


if __name__ == "__main__":
    main()
