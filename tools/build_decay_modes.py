"""Build the alpha decay fraction table.

    python tools/build_decay_modes.py --chain chain_endfb81.xml

The UK waste categories limit alpha activity and beta/gamma activity separately,
so splitting a material's activity needs to know what fraction of each nuclide's
decays are alpha. Two sources are combined.

The IAEA Nuclear Data Section ground state table gives up to three decay modes
per nuclide with their branching percentages, and is used wherever it records
an alpha branch.

It publishes ground states only, and says nothing usable for a ground state
whose branches are unmeasured. An earlier version of this script took absence
from it to mean "no alpha branch", on the grounds that metastable states decay
by isomeric transition or beta. That is wrong where it matters most: Bi-210m, a
3 million year activation product of bismuth and lead, decays entirely by
alpha, as do Po-211m and Po-212m, and Am-242m has an alpha branch. Every one of
them was counted as a beta emitter and tested against the 12 GBq/te limit in
place of the 4 GBq/te one.

So the rest comes from an OpenMC depletion chain, which carries the decay modes
and branching ratios of the ENDF/B decay sublibrary for every state, isomers
included, and is the same evaluation the half-lives come from. Every nuclide in
``half_life.json`` gets an explicit entry, zero included, so that "no alpha
branch" is a recorded fact and a nuclide missing from the table is one neither
source covers, which the library treats conservatively and reports.

The chain is not downloaded, because OpenMC distributes its chains from file
sharing links that are not stable enough to hard-code. Without ``--chain`` the
entries a previous run took from a chain are carried forward from the existing
table, and the output says so.
"""
from __future__ import annotations

import argparse
import csv
import io
import json
import urllib.request
import xml.etree.ElementTree as ElementTree
from datetime import date
from pathlib import Path

from radiological_material_clearance_finder import nuclide as nuc

URL = "https://nds.iaea.org/relnsd/v1/data?fields=ground_states&nuclides=all"
DATA = Path(__file__).resolve().parents[1] / "crates" / "radiological-material-clearance-finder" / "data"


def fetch(url: str) -> str:
    request = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(request, timeout=180) as handle:
        return handle.read().decode("utf-8", errors="replace")


def parse(text: str) -> dict[str, float]:
    """Return {nuclide: fraction of decays that are alpha}, omitting zeroes."""
    fractions: dict[str, float] = {}
    reader = csv.DictReader(io.StringIO(text))
    for row in reader:
        symbol = (row.get("symbol") or "").strip()
        if not symbol or symbol == "n":
            continue
        try:
            mass = int(row["z"]) + int(row["n"])
            name = nuc.normalise(f"{symbol}{mass}")
        except (ValueError, KeyError, nuc.NuclideNameError):
            continue
        # An alpha branch with no measured intensity gets only the intensity the
        # measured branches leave unaccounted for. Giving it a flat 100 percent
        # made nuclides that are almost entirely beta emitters look like pure
        # alpha emitters, which would put their activity in the wrong half of
        # the UK alpha and beta or gamma split.
        alpha = 0.0
        measured = 0.0
        unmeasured_alpha = False
        unmeasured_other = False
        for index in (1, 2, 3):
            mode = (row.get(f"decay_{index}") or "").strip().upper()
            if not mode:
                continue
            raw = (row.get(f"decay_{index}_%") or "").strip()
            try:
                value = float(raw)
            except ValueError:
                if mode == "A":
                    unmeasured_alpha = True
                else:
                    unmeasured_other = True
                continue
            measured += value
            if mode == "A":
                alpha += value
        # The remainder only belongs to alpha when alpha is the only branch
        # whose intensity is unknown. With another unmeasured branch competing
        # for it, handing the lot to alpha would overstate the alpha fraction
        # and put activity in the wrong half of the UK alpha and beta or gamma
        # split.
        if unmeasured_alpha and not unmeasured_other:
            alpha += max(0.0, 100.0 - measured)
        if alpha > 0.0:
            fractions[name] = min(alpha, 100.0) / 100.0
    return fractions


def parse_chain(path: Path) -> tuple[dict[str, float], str]:
    """Return ``({nuclide: alpha fraction}, description)`` from an OpenMC chain.

    Every radioactive nuclide in the chain is returned, with 0.0 for one that
    has no alpha branch. A decay counts as alpha when alpha emission is its
    first step, so ``alpha`` counts and ``beta-,alpha``, a beta decay followed
    by a delayed alpha, does not: the nuclide's own decay is the beta.
    """
    fractions: dict[str, float] = {}
    for node in ElementTree.parse(path).getroot().iter("nuclide"):
        if node.get("half_life") is None:
            continue
        try:
            name = nuc.normalise(node.get("name"))
        except nuc.NuclideNameError:
            continue
        alpha = sum(
            float(decay.get("branching_ratio"))
            for decay in node.findall("decay")
            if decay.get("type", "").split(",")[0] == "alpha"
        )
        fractions[name] = min(alpha, 1.0)
    if len(fractions) < 3000:
        raise SystemExit(
            f"only {len(fractions)} radioactive nuclides in {path}, which is not a "
            f"full decay chain"
        )
    return fractions, path.name


def combine(
    livechart: dict[str, float], chain: dict[str, float], half_lives: dict[str, float]
) -> tuple[dict[str, float], list[str], list[str]]:
    """Merge the two sources into one table covering every half-life nuclide.

    Returns:
        ``(values, from_chain, uncovered)``. ``from_chain`` lists the nuclides
        with an alpha branch that only the chain supplied; ``uncovered`` lists
        any nuclide with a half-life that neither source says anything about.
    """
    values = dict(livechart)
    from_chain = []
    uncovered = []
    for name in half_lives:
        if name in livechart:
            continue
        if name in chain:
            values[name] = chain[name]
            if chain[name] > 0.0:
                from_chain.append(name)
        else:
            uncovered.append(name)
    return dict(sorted(values.items())), sorted(from_chain), sorted(uncovered)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cached", type=Path, help="local Livechart CSV, else downloaded")
    parser.add_argument(
        "--chain", type=Path,
        help="OpenMC depletion chain XML built from the ENDF/B decay sublibrary",
    )
    args = parser.parse_args()

    text = args.cached.read_text(errors="replace") if args.cached else fetch(URL)
    fractions = parse(text)
    if len(fractions) < 100:
        raise SystemExit(f"only {len(fractions)} alpha emitters found, expected several hundred")

    half_lives = json.loads((DATA / "half_life.json").read_text())["values"]
    target = DATA / "alpha_fraction.json"
    if args.chain:
        chain, chain_name = parse_chain(args.chain)
        chain_retrieved = date.today().isoformat()
    else:
        # Carry forward what an earlier run took from a chain, and nothing else.
        previous = json.loads(target.read_text()) if target.exists() else {}
        chain_name = previous.get("_chain", "")
        chain_retrieved = previous.get("_chain_retrieved", "")
        if not chain_name:
            raise SystemExit(
                "no --chain was given and the existing table records none to carry "
                "forward. Pass an OpenMC depletion chain built from the ENDF/B decay "
                "sublibrary."
            )
        chain = {
            name: value
            for name, value in previous["values"].items()
            if name not in fractions
        }
        print(f"no --chain given: carried forward {len(chain)} entries from {chain_name}")

    values, from_chain, uncovered = combine(fractions, chain, half_lives)
    if uncovered:
        raise SystemExit(
            f"{len(uncovered)} nuclides with a half-life have no decay mode in either "
            f"source, so their alpha fraction would be a guess: {uncovered[:12]}"
        )
    for name in ("Bi210_m1", "Po212_m1", "Am242_m1"):
        if not values.get(name, 0.0) > 0.0:
            raise SystemExit(
                f"{name} has no alpha branch in the result, but it is an alpha "
                f"emitter. The chain does not carry isomers, or was misread."
            )

    payload = {
        "_source": (
            "IAEA Nuclear Data Section, Livechart ground state table, where it "
            "records an alpha branch; otherwise the decay modes of the ENDF/B decay "
            "sublibrary as carried by an OpenMC depletion chain"
        ),
        "_url": URL,
        "_retrieved": date.today().isoformat() if not args.cached else _previous_retrieved(target),
        "_chain": chain_name,
        "_chain_retrieved": chain_retrieved,
        "_note": (
            "Fraction of decays proceeding by alpha emission. Every nuclide with a "
            "half-life in half_life.json has an entry, 0.0 meaning the sources record "
            "no alpha branch, so a nuclide absent from this table is one neither "
            "source covers. Ground states with an alpha branch in the Livechart table "
            "take its value. The Livechart endpoint publishes ground states only, so "
            "metastable states, and ground states it records no alpha intensity for, "
            "take the ENDF/B branching ratio from the chain: "
            f"{len(from_chain)} of those have an alpha branch, among them Bi-210m, "
            "which decays entirely by alpha."
        ),
        "values": values,
    }
    target.write_text(json.dumps(payload, indent=1) + "\n")
    nonzero = sum(1 for v in values.values() if v > 0.0)
    print(f"alpha_fraction.json: {len(values)} nuclides, {nonzero} with an alpha branch, "
          f"{len(from_chain)} of them from the chain")
    for name in ("Am241", "Pu239", "U238", "Ra226", "Po210", "Bi212", "Sr90", "Cs137",
                 "Bi210_m1", "Am242_m1", "Bk248"):
        print(f"  {name:8} {values.get(name, 0.0):.4f}")


def _previous_retrieved(target: Path) -> str:
    """The Livechart retrieval date already recorded, for a build from a cache."""
    if target.exists():
        recorded = json.loads(target.read_text()).get("_retrieved")
        if recorded:
            return recorded
    return date.today().isoformat()


if __name__ == "__main__":
    main()
