"""Read Fetter's own Table 2 and reconcile the Fetter limit set with it.

    python tools/enrich_fetter.py [--pdf PATH]

OpenMC's Fetter dict, which ``build_us.py`` extracts, differs from the paper in
three ways that matter, and this module is what corrects them. ``build_us.py``
calls `apply` on every run, so the set cannot be written without them; running
this file on its own re-applies them to the ``us.json`` already on disk.

* It keeps only the conservative lower bound where the paper gives a range.
  The top of each range goes in ``limits_upper``.
* It drops the rows marked TMSA (theoretical maximum specific activity, meaning
  effectively unlimited) entirely. H-3, Kr-85, Zr-93 and others then look like
  nuclides the paper says nothing about, when it says they need no limit at
  all. They go in ``unlimited``.
* It keys three isomers to the wrong state. The paper prints "Hf-178m" with a
  half-life of 31 y, "Ir-192m" with 241 y and "Eu-150m" with 36 y, and covers
  only half-lives above 5 y. OpenMC writes these as ``Hf178_m1`` (4 s),
  ``Ir192_m1`` (87 s) and ``Eu150_m1`` (12.8 h). The states the paper means are
  ``Hf178_m2``, ``Ir192_m2`` and the ``Eu150`` ground state, so keyed OpenMC's
  way the long lived states in an inventory match no limit and are ignored.
  The half-life the paper prints beside each name decides the state, see
  `resolve_states`.

Source: Fetter, Cheng and Mann, "Long-term radioactive waste from fusion
reactors: Part II", Fusion Engineering and Design 13(2) 239-246 (1990),
doi:10.1016/0920-3796(90)90104-E.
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
from _tables import checkout_half_lives, retrieved_date  # noqa: E402
from radiological_material_clearance_finder import nuclide as nuc  # noqa: E402

PDF_URL = (
    "https://fetter.it-prod-webhosting.aws.umd.edu/sites/default/files/fetter/files/"
    "1990-FED-RadWaste.pdf"
)
DATA = Path(__file__).resolve().parents[1] / "crates" / "radiological-material-clearance-finder" / "data" / "limits"

#: The table covers half-lives between 5 y and 1e12 y, in seconds.
YEAR = 365.25 * 86400.0
SHORTEST_HALF_LIFE = 5.0 * YEAR
#: How many limits and TMSA rows the published table holds. A parse that finds
#: fewer has lost rows to a layout change and must not be written.
EXPECTED_LIMITS = 81
EXPECTED_UNLIMITED = 20

_NUMBER = r"\d+\.?\d*\.?E[+-]\d+"
# Name, half-life with its unit, then the limit. The half-life column is what
# identifies the state, so it is captured, not skipped. A second isomer would
# be written "m2" or "n", which the name pattern allows.
_ROW = re.compile(
    rf"^\s*([A-Z][a-z]?-\d{{1,3}}(?:[mn]\d?)?)\s+"
    rf"(\d+\.?\d*)\s*([kMG]?)y\s+"
    rf"(TMSA|{_NUMBER}(?:\s*-\s*{_NUMBER})?)",
)
_PREFIX = {"": 1.0, "k": 1e3, "M": 1e6, "G": 1e9}


def fetch(url: str, destination: Path) -> None:
    request = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(request, timeout=180) as handle:
        destination.write_bytes(handle.read())


def to_text(pdf: Path) -> str:
    try:
        result = subprocess.run(
            ["pdftotext", "-layout", str(pdf), "-"],
            check=True, capture_output=True, text=True,
        )
    except FileNotFoundError:
        raise SystemExit("pdftotext is not installed (poppler-utils)") from None
    return result.stdout


def paper_text(pdf: Path | None) -> str:
    """The text of the paper, from a local copy or downloaded."""
    if pdf is not None:
        return to_text(pdf)
    with tempfile.TemporaryDirectory() as workdir:
        target = Path(workdir) / "fetter.pdf"
        fetch(PDF_URL, target)
        return to_text(target)


def parse_table2(text: str) -> tuple[dict[str, float], dict[str, float], list[str], dict[str, float]]:
    """Return ``(lower, upper, unlimited, half_lives)`` from Table 2.

    All four are keyed by the name as the paper prints it, read literally, so
    "Hf-178m" is ``Hf178_m1`` here. `resolve_states` then says which state each
    name means. ``half_lives`` is the paper's own column, in seconds.
    """
    lower: dict[str, float] = {}
    upper: dict[str, float] = {}
    unlimited: list[str] = []
    half_lives: dict[str, float] = {}

    for line in text.splitlines():
        match = _ROW.match(line)
        if not match:
            continue
        try:
            name, _marker = nuc.parse_regulatory(match.group(1))
        except nuc.NuclideNameError:
            continue
        half_lives[name] = float(match.group(2)) * _PREFIX[match.group(3)] * YEAR
        value = match.group(4)
        if value == "TMSA":
            if name not in unlimited:
                unlimited.append(name)
            continue
        # "6.E+02" or "6.E+02 - 6.E+03". The exponent sign is inside the token,
        # so splitting on "-" would break "2.E-01". Match whole numbers instead.
        parts = re.findall(_NUMBER, value)
        numbers = [float(p.replace(".E", "E")) for p in parts]
        lower[name] = numbers[0]
        if len(numbers) > 1:
            upper[name] = numbers[-1]
    return lower, upper, unlimited, half_lives


def resolve_states(printed: dict[str, float]) -> dict[str, str]:
    """Decide which state each printed name means, from its printed half-life.

    A name is re-keyed when the half-life the paper prints disagrees with the
    state the name now denotes by more than a factor of four, and agrees with
    exactly one other state of the same nuclide to within a factor of two. That
    is "Hf-178m" at 31 y, "Ir-192m" at 241 y and "Eu-150m" at 36 y: in each
    case the state the name denotes today is shorter than the 5 y floor of the
    table, so it cannot be the one meant.

    A printed half-life that matches no state is reported and the name kept.
    The paper is from 1990 and some evaluations have moved a long way since:
    it gives Fe-60 as 0.1 My where the value is now 2.6 My, and Se-79 as 65 ky
    against 295 ky. Those are the same state with an old number, not a naming
    problem.

    Raises:
        SystemExit: If the state settled on is shorter lived than the table's
            own 5 y floor, since a limit keyed to such a state is keyed wrongly.
    """
    ours = checkout_half_lives()
    states: dict[str, str] = {}
    problems = []
    moved = []
    for name, published in printed.items():
        own = ours.get(name)
        if own is not None and 0.25 <= own / published <= 4.0:
            continue
        base = name.split("_m")[0]
        matches = [
            state for state in (base, f"{base}_m1", f"{base}_m2")
            if state != name and state in ours and 0.5 <= ours[state] / published <= 2.0
        ]
        if len(matches) == 1:
            states[name] = matches[0]
        else:
            moved.append(f"{name}: paper {published:.3g} s, decay data {own}")
    if moved:
        print(f"{len(moved)} printed half-lives match no state and are taken to be "
              f"the named state with an older value: " + "; ".join(moved))
    for name in printed:
        state = states.get(name, name)
        if state in ours and ours[state] < SHORTEST_HALF_LIFE:
            problems.append(
                f"{name} resolves to {state}, whose half-life of {ours[state]:.3g} s "
                f"is below the table's 5 y floor"
            )
    if problems:
        raise SystemExit(
            "these Table 2 rows are keyed to a state the table cannot mean:\n  "
            + "\n  ".join(problems)
        )
    return states


def apply(entry: dict, text: str) -> dict[str, str]:
    """Reconcile the Fetter set, as extracted from OpenMC, with the paper.

    Re-keys the isomers `resolve_states` identifies, then adds ``limits_upper``
    and ``unlimited``. Nothing is written unless every OpenMC limit is found in
    the paper with the same lower bound, so a parse that has lost rows or
    misread a number cannot produce a set.

    Args:
        entry: The Fetter set, modified in place. Its limits may be keyed
            either OpenMC's way or already re-keyed, so this is safe to re-run.
        text: The paper, as text.

    Returns:
        The names re-keyed, from the literal reading to the state meant.
    """
    lower, upper, unlimited, printed = parse_table2(text)
    states = resolve_states(printed)

    def keyed(values: dict[str, float]) -> dict[str, float]:
        return {states.get(name, name): value for name, value in values.items()}

    lower, upper = keyed(lower), keyed(upper)
    unlimited = sorted(states.get(name, name) for name in unlimited)
    existing = keyed({nuc.normalise(k): v for k, v in entry["limits"].items()})

    disagreeing = {
        name: (existing[name], lower[name])
        for name in set(existing) & set(lower)
        if abs(existing[name] - lower[name]) > 1e-9 * max(existing[name], lower[name])
    }
    missing = sorted(set(existing) - set(lower))
    print(f"parsed {len(lower)} limits, {len(upper)} ranges, {len(unlimited)} TMSA rows")
    print(f"OpenMC has {len(existing)}; {len(set(existing) & set(lower))} in common, "
          f"{len(disagreeing)} disagreeing, re-keyed {states}")
    for name, (theirs, ours) in list(disagreeing.items())[:10]:
        print(f"    {name}: OpenMC {theirs}, paper {ours}")
    if disagreeing or missing:
        raise SystemExit(
            f"the paper and OpenMC disagree ({len(disagreeing)} lower bounds differ, "
            f"{len(missing)} OpenMC limits not found in the paper: {missing[:8]}), so "
            f"the parse is not trustworthy and nothing was written"
        )
    if len(lower) != EXPECTED_LIMITS or len(unlimited) != EXPECTED_UNLIMITED or not upper:
        raise SystemExit(
            f"Table 2 was read as {len(lower)} limits, {len(upper)} ranges and "
            f"{len(unlimited)} TMSA rows, but it holds {EXPECTED_LIMITS} limits and "
            f"{EXPECTED_UNLIMITED} TMSA rows. The layout of the PDF text has changed."
        )

    entry["limits"] = existing
    entry["limits_upper"] = {k: upper[k] for k in sorted(upper)}
    entry["unlimited"] = unlimited
    # Assignment rather than accumulation, so re-running the tool does not append
    # the sentence a second time.
    marker = " The paper gives "
    base = entry["notes"]
    if marker in base:
        base = base[: base.index(marker)]
    entry["notes"] = base + (
        f" The paper gives {len(upper)} of these limits as a range, whose upper "
        f"bound is in limits_upper, and marks {len(unlimited)} nuclides TMSA "
        f"(theoretical maximum specific activity), meaning no limit applies. Those "
        f"are listed in unlimited so they are reported as covered rather than as "
        f"activity the index ignores. The paper names three isomers by a bare m, "
        f"and the half-life it prints beside each identifies the state: "
        + ", ".join(
            f"{old.replace('_m1', 'm')} is {new}" for old, new in sorted(states.items())
        )
        + ". OpenMC's waste.py keys them to the first isomer, which in each case "
        "is shorter lived than the 5 y floor of the table."
    )
    return states


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pdf", type=Path)
    args = parser.parse_args()

    text = paper_text(args.pdf)
    payload = json.loads((DATA / "us.json").read_text())
    entry = next(s for s in payload["sets"] if s["name"] == "Fetter")
    apply(entry, text)
    entry["retrieved"] = retrieved_date(DATA / "us.json", "Fetter", downloaded=args.pdf is None)
    (DATA / "us.json").write_text(json.dumps(payload, indent=1) + "\n")
    print(f"wrote {DATA / 'us.json'}")
    print(f"unlimited: {entry['unlimited']}")


if __name__ == "__main__":
    main()
