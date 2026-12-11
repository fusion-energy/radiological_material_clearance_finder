"""Re-download every official source and diff it against the shipped tables.

    python tools/verify_tables.py

Regulations are amended and published texts get corrected. This re-runs each
build script against a freshly downloaded source and reports any difference, so
drift is caught deliberately rather than discovered in a result.

The shipped tables are restored afterwards whatever happens, so this never
leaves the working tree modified.

Two different things can go wrong and they are reported apart, because they
call for different responses. A *difference* means a builder ran and produced a
table that is not the shipped one: the source has changed, or the shipped table
was edited by hand. A *failure* means a builder did not finish: a source could
not be reached, its layout changed so far that the parse refused it, or the
script itself is broken. A failure says nothing about whether the law changed,
and used to be printed as one line among the differences.

Exit status: 0 if every table matches, 1 if any differs, 2 if any builder
failed (whether or not others differ).

The builders import the installed package, so install it first, with
``maturin develop`` or ``pip install .``. They used to put the source tree's
``python/`` directory at the front of ``sys.path``, which shadowed an installed
wheel with a package that has no compiled extension, so on a machine that had
only run ``pip install .`` every builder died on import before contacting a
source. That is how this check came to fail every week in CI without once
looking at a regulation.
"""
from __future__ import annotations

import json
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "crates" / "radiological-material-clearance-finder" / "data"
LIMITS = DATA / "limits"

#: ``(table, script, arguments)``, in an order that matters: the IAEA builder
#: cross-checks against the EU table, so the EU table is rebuilt first.
#:
#: Every limit table is here except the NRC part of ``us.json``, which is
#: extracted from OpenMC's source and has nothing to download; the Fetter part
#: is re-read from the paper by ``enrich_fetter.py``, which re-applies the
#: paper to the shipped set and so shows any change in what the paper parses to.
#: ``build_uk_waste.py`` downloads nothing either, since the policy states its
#: thresholds in prose, but it is run so that a hand edit to ``uk_waste.json``
#: shows up as a difference from the script that is meant to produce it.
BUILDERS = [
    ("limits/uk_epr16.json", "build_uk_epr16.py", []),
    ("limits/uk_irr17.json", "build_uk_irr17.py", []),
    ("limits/de_strlschv.json", "build_de_strlschv.py", []),
    ("limits/eu_bss.json", "build_eu_bss.py", []),
    ("limits/iaea.json", "build_iaea.py", []),
    ("limits/uk_waste.json", "build_uk_waste.py", []),
    ("limits/us.json", "enrich_fetter.py", []),
    # Without --chain this re-reads the IAEA decay mode table and carries the
    # ENDF/B entries forward, so it checks the part that has a URL.
    ("alpha_fraction.json", "build_decay_modes.py", []),
]

#: Tables no builder above regenerates, and what holds them instead.
NOT_REBUILT = {
    "half_life.json": (
        "copied from OpenMC's half_life.json by build_decay_data.py, which needs "
        "an OpenMC checkout, and completed there from the IAEA Livechart table"
    ),
    "atomic_mass.json": (
        "parsed from AME2020 by build_decay_data.py, which also needs the "
        "half-life table above"
    ),
}

#: Fields that are prose or bookkeeping, not part of what a set limits. Every
#: other field is compared, so a field added to the format later is compared by
#: default instead of being silently left out, which is how the "sec" chains,
#: the Fetter ranges and the 100 second scope rule went unchecked.
IGNORED_FIELDS = {"name", "label", "notes", "retrieved", "source", "url", "jurisdiction"}


def content_of(path: Path) -> dict:
    """What a table limits, keyed by set name, without dates and prose."""
    payload = json.loads(path.read_text())
    if "sets" not in payload:
        # A decay table: one flat mapping of values.
        return {path.name: {"values": payload.get("values", {})}}
    return {
        entry["name"]: {k: v for k, v in entry.items() if k not in IGNORED_FIELDS}
        for entry in payload["sets"]
    }


def describe(set_name: str, field: str, old, new) -> list[str]:
    """Say how one field of one set changed."""
    if isinstance(old, dict) and isinstance(new, dict):
        problems = []
        added = sorted(set(new) - set(old))
        removed = sorted(set(old) - set(new))
        changed = sorted(key for key in set(old) & set(new) if old[key] != new[key])
        if added:
            problems.append(f"{set_name}: {field} gained {len(added)}: {added[:8]}")
        if removed:
            problems.append(f"{set_name}: {field} lost {len(removed)}: {removed[:8]}")
        if changed:
            detail = [(k, old[k], new[k]) for k in changed[:6]]
            problems.append(f"{set_name}: {field} changed {len(changed)}: {detail}")
        return problems
    return [f"{set_name}: {field} changed from {old!r} to {new!r}"]


def compare(name: str, before: dict, after: dict) -> list[str]:
    problems = []
    for set_name in sorted(set(before) | set(after)):
        if set_name not in after:
            problems.append(f"{name}: {set_name} disappeared from the source")
            continue
        if set_name not in before:
            problems.append(f"{name}: {set_name} is new in the source")
            continue
        old, new = before[set_name], after[set_name]
        for field in sorted(set(old) | set(new)):
            # An absent field and an empty one mean the same thing to the loader.
            a, b = old.get(field), new.get(field)
            if a == b or (not a and not b):
                continue
            problems.extend(describe(set_name, field, a if a is not None else {}, b if b is not None else {})
                            if isinstance(a or b, dict)
                            else describe(set_name, field, a, b))
    return problems


def main() -> int:
    with tempfile.TemporaryDirectory() as backup_dir:
        backup = Path(backup_dir) / "data"
        shutil.copytree(DATA, backup)
        differences: list[str] = []
        failures: list[str] = []
        try:
            for filename, script, arguments in BUILDERS:
                print(f"--- {script}")
                before = content_of(backup / filename)
                result = subprocess.run(
                    [sys.executable, str(ROOT / "tools" / script), *arguments],
                    capture_output=True, text=True,
                )
                if result.returncode != 0:
                    tail = (result.stderr.strip() or result.stdout.strip()).splitlines()[-6:]
                    failures.append(f"{script} did not finish:\n      " + "\n      ".join(tail))
                    continue
                differences.extend(compare(filename, before, content_of(DATA / filename)))
        finally:
            shutil.rmtree(DATA)
            shutil.copytree(backup, DATA)

    shipped = sorted(str(path.relative_to(DATA)) for path in DATA.rglob("*.json"))
    checked = sorted({name for name, _, _ in BUILDERS})
    unlisted = sorted(set(shipped) - set(checked) - set(NOT_REBUILT))
    if unlisted:
        failures.append(
            f"{unlisted} ship with the library but no builder here regenerates them "
            f"and NOT_REBUILT does not say why, so nothing checks them"
        )

    if differences:
        print(f"\n{len(differences)} difference(s) between the sources and the shipped tables:")
        for problem in differences:
            print(f"  {problem}")
        print("\nRe-run the build scripts to adopt the change once it has been reviewed.")
    if failures:
        print(f"\n{len(failures)} builder(s) FAILED, which is not a difference in any "
              f"source and says nothing about whether one changed:")
        for problem in failures:
            print(f"  {problem}")
    print("\nThe shipped tables have been restored.")
    if failures:
        return 2
    if differences:
        return 1

    print(f"{len(checked)} of {len(shipped)} tables were regenerated and match.")
    print("us.json: only the Fetter set is re-read, from the paper. The NRC sets are "
          "extracted from OpenMC's source by build_us.py and have no download.")
    for name, reason in NOT_REBUILT.items():
        print(f"Not regenerated: {name}, {reason}.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
