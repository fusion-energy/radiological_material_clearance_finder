"""Build the US limit sets from OpenMC's waste.py.

    python tools/build_us.py [--waste-py PATH]

The Fetter and 10 CFR 61.55 tables are extracted from the source of
``openmc/waste.py`` with :mod:`ast`, not by importing OpenMC, so this runs
without OpenMC installed and cannot execute anything from that file. Extracting
rather than retyping is what makes the numbers agree with OpenMC by
construction.

The NRC values were verified against the eCFR text of 10 CFR 61.55 as of
2026-09-01, which is unchanged since 66 FR 55792 (2 November 2001).

OpenMC's Fetter dict is not the whole of the paper's Table 2, and keys three
isomers to the wrong state. ``enrich_fetter.apply`` reconciles it with the paper
and is called here on every run, so this script cannot write a Fetter set
without its ranges, its unlimited rows and the right isomers. That used to be a
separate second step, and running this script alone silently dropped them.
"""
from __future__ import annotations

import argparse
import ast
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import enrich_fetter  # noqa: E402
from _tables import portable_origin, retrieved_date  # noqa: E402


DATA = Path(__file__).resolve().parents[1] / "crates" / "radiological-material-clearance-finder" / "data" / "limits"
DEFAULT_WASTE_PY = Path.home() / "openmc" / "openmc" / "waste.py"


def _branches(source: str) -> dict[str, list[ast.stmt]]:
    """Return the body of each ``limits == '<name>'`` branch, keyed by name."""
    tree = ast.parse(source)
    function = next(
        node
        for node in ast.walk(tree)
        if isinstance(node, ast.FunctionDef) and node.name == "_waste_disposal_rating"
    )
    found: dict[str, list[ast.stmt]] = {}
    stack = list(function.body)
    while stack:
        node = stack.pop(0)
        if not isinstance(node, ast.If):
            continue
        test = node.test
        if (
            isinstance(test, ast.Compare)
            and isinstance(test.left, ast.Name)
            and test.left.id == "limits"
            and isinstance(test.comparators[0], ast.Constant)
        ):
            found[test.comparators[0].value] = node.body
        stack.extend(node.orelse)
    return found


def _extract(body: list[ast.stmt]) -> tuple[dict, dict, dict]:
    """Pull base limits, metal overrides and per-gram limits out of a branch."""
    base: dict[str, float] = {}
    metal: dict[str, float] = {}
    per_gram: dict[str, float] = {}

    for node in body:
        # limits = {...}, possibly with "X if metal else Y" values
        if isinstance(node, ast.Assign) and isinstance(node.value, ast.Dict):
            for key, value in zip(node.value.keys, node.value.values):
                name = key.value
                if isinstance(value, ast.IfExp):
                    # 35.0 if metal else 3.5
                    metal[name] = ast.literal_eval(value.body)
                    base[name] = ast.literal_eval(value.orelse)
                else:
                    base[name] = ast.literal_eval(value)

        # if metal: limits['C14'] = 80.0
        elif isinstance(node, ast.If) and isinstance(node.test, ast.Name) and node.test.id == "metal":
            for inner in node.body:
                if isinstance(inner, ast.Assign) and isinstance(inner.targets[0], ast.Subscript):
                    metal[inner.targets[0].slice.value] = ast.literal_eval(inner.value)

        # limits.update({'Pu241': 3500.0 * factor})  -> nCi/g entries
        elif isinstance(node, ast.Expr) and isinstance(node.value, ast.Call):
            call = node.value
            if getattr(call.func, "attr", None) == "update" and isinstance(call.args[0], ast.Dict):
                for key, value in zip(call.args[0].keys, call.args[0].values):
                    if isinstance(value, ast.BinOp) and isinstance(value.op, ast.Mult):
                        per_gram[key.value] = ast.literal_eval(value.left)
                    else:
                        base[key.value] = ast.literal_eval(value)
    return base, metal, per_gram


FETTER_NOTES = (
    "Table 2 of Fetter, Cheng and Mann, Long-term radioactive waste from fusion "
    "reactors: Part II, Fusion Engineering and Design 13(2) 239-246 (1990), "
    "doi:10.1016/0920-3796(90)90104-E. Specific activity limits for class C "
    "disposal of activated metal, for nuclides with half-lives between 5 y and "
    "1e12 y. Where the paper gives a range, the conservative lower bound is used "
    "here."
)

NRC_NOTES = (
    "10 CFR 61.55 Tables 1 and 2, verified against the eCFR text dated "
    "2026-09-01. Values in Ci/m3 except the transuranic entries of Table 1, "
    "which the regulation gives in nCi/g and which are held in limits_per_gram. "
    "The activated metal values are separate rows in the regulation, so metal "
    "overrides both replace limits (C-14, Ni-63) and add nuclides that have no "
    "non-metal limit at all (Ni-59, Nb-94)."
)

#: Table 1 limits "alpha emitting transuranic nuclides with half-life greater
#: than 5 years" to 100 nCi/g as a class, without naming them. OpenMC's list of
#: which nuclides that is leaves out Am-242m, a transuranic isomer with a 141
#: year half-life and an alpha branch, so it is added here to what is extracted.
NRC_LONG_PER_GRAM_ADDITIONS = {"Am242_m1": 100.0}

NRC_LONG_NOTES = (
    NRC_NOTES
    + " Table 1 limits alpha emitting transuranic nuclides with half-life greater "
    "than 5 years to 100 nCi/g as a class and does not list them. The nuclides "
    "held here are the ones OpenMC's waste.py lists, with one addition: Am-242m "
    "(Am242_m1), a 141 year alpha emitting transuranic isomer that OpenMC's list "
    "omits."
)

#: Table 2 prints an asterisk and no value in the Class B and Class C columns
#: for three rows. Note 1 to the table says there are no limits established for
#: these radionuclides in Class B or C wastes.
NRC_SHORT_BC_UNLIMITED = ["Co60", "H3"]

NRC_SHORT_BC_NOTES = (
    NRC_NOTES
    + " Table 2 prints no value in this column for H-3, Co-60 and the total of all "
    "nuclides with less than 5 year half-life: note 1 to the table says no limits "
    "are established for them in Class B or C wastes. H-3 and Co-60 are therefore "
    "in unlimited, and the dynamic rule nrc_short_lived_unlimited reports every "
    "nuclide with a half-life under 5 years as unlimited too, so none of them reads "
    "as activity the table is silent about."
)

LABELS = {
    "Fetter": ("Fetter class C disposal limits", FETTER_NOTES),
    "NRC_long": ("10 CFR 61.55 Table 1, long lived radionuclides", NRC_LONG_NOTES),
    "NRC_short_A": ("10 CFR 61.55 Table 2 column 1, Class A", NRC_NOTES),
    "NRC_short_B": ("10 CFR 61.55 Table 2 column 2, Class B", NRC_SHORT_BC_NOTES),
    "NRC_short_C": ("10 CFR 61.55 Table 2 column 3, Class C", NRC_SHORT_BC_NOTES),
}

URLS = {
    "Fetter": "https://doi.org/10.1016/0920-3796(90)90104-E",
}
NRC_URL = "https://www.ecfr.gov/current/title-10/chapter-I/part-61/subpart-C/section-61.55"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--waste-py", type=Path, default=DEFAULT_WASTE_PY)
    parser.add_argument(
        "--fetter-pdf", type=Path, help="local copy of the Fetter paper, else downloaded"
    )
    args = parser.parse_args()

    if not args.waste_py.exists():
        raise SystemExit(f"not found: {args.waste_py}")
    branches = _branches(args.waste_py.read_text())

    sets = []
    for name in ("Fetter", "NRC_long", "NRC_short_A", "NRC_short_B", "NRC_short_C"):
        if name not in branches:
            raise SystemExit(f"{name} branch not found in {args.waste_py}")
        base, metal, per_gram = _extract(branches[name])
        if name == "NRC_long":
            for added, value in NRC_LONG_PER_GRAM_ADDITIONS.items():
                if added in per_gram:
                    raise SystemExit(
                        f"{added} is now in OpenMC's {name} list, so it is no longer an "
                        f"addition. Remove it from NRC_LONG_PER_GRAM_ADDITIONS."
                    )
                per_gram[added] = value
        label, notes = LABELS[name]
        entry = {
            "name": name,
            "label": label,
            "jurisdiction": "US",
            "units": "Ci/m3",
            "limits": base,
            "threshold": 1.0,
            "source": "Fetter et al. (1990)" if name == "Fetter" else "10 CFR 61.55",
            "url": URLS.get(name, NRC_URL),
            # The NRC values are read out of OpenMC's source, which is not a
            # retrieval of the regulation, so their date is carried forward.
            "retrieved": retrieved_date(
                DATA / "us.json", name,
                downloaded=name == "Fetter" and args.fetter_pdf is None,
            ),
            "notes": notes,
        }
        if metal:
            entry["metal_overrides"] = metal
        if per_gram:
            entry["limits_per_gram"] = per_gram
        if name == "NRC_short_A":
            entry["dynamic_rule"] = "nrc_short_lived_class_a"
        if name in ("NRC_short_B", "NRC_short_C"):
            entry["unlimited"] = NRC_SHORT_BC_UNLIMITED
            entry["dynamic_rule"] = "nrc_short_lived_unlimited"
        if name == "Fetter":
            enrich_fetter.apply(entry, enrich_fetter.paper_text(args.fetter_pdf))
        sets.append(entry)
        print(f"{name:14} {len(base):3} limits, {len(metal)} metal, {len(per_gram)} nCi/g")

    payload = {
        "_generated_by": "tools/build_us.py",
        "_extracted_from": portable_origin(args.waste_py),
        "sets": sets,
    }
    (DATA / "us.json").write_text(json.dumps(payload, indent=1) + "\n")
    print(f"wrote {DATA / 'us.json'}")


if __name__ == "__main__":
    main()
