"""Run the Python snippets in the docs and compare them with the pasted output.

The pages say their output was pasted verbatim from a run, and this is what
keeps that true. Every fenced ``python`` block in a page is executed, in order
and in one namespace, and when the next fenced block is a ``text`` block its
content must equal what the snippet printed. Each page runs in its own
interpreter, because the snippets register limit sets and the registry has no
way to forget one.

To refresh the pasted output after a deliberate change, run

    DOCS_REGENERATE=1 pytest tests/test_docs.py

which rewrites the ``text`` blocks in place. Read the diff before committing
it: a changed number is a changed answer.

Two HTML comments, invisible in the built site, adjust the check for the block
that follows them:

``<!-- docs-test: skip-output -->``
    Before a ``text`` block whose content is not reproducible from a checkout,
    such as the release version.

``<!-- docs-test: rendered -->``
    Before a ``python`` block whose output is pasted into the page as Markdown
    instead of into a ``text`` block. Every line it prints must appear in the
    page.

Which pages are run is ``PAGES``, and every other page in the ``mkdocs.yml``
navigation has to be listed in ``NOT_RUN`` with the reason, so a new or renamed
page cannot drop out of the check unnoticed. ``openmc.md`` is the one page whose
snippets need something the ordinary environment lacks: they are always
compiled, and executed by a test marked ``openmc`` when OpenMC is installed.
"""

from __future__ import annotations

import ast
import contextlib
import importlib
import io
import os
import re
import subprocess
import sys
import warnings
from dataclasses import dataclass
from pathlib import Path

import pytest

import radiological_material_clearance_finder as rmcf

ROOT = Path(__file__).resolve().parents[1]
DOCS = ROOT / "docs"
MKDOCS = ROOT / "mkdocs.yml"

# The sdist ships the tests without the docs, and publish.yml runs the suite
# from it. That is the only case in which these tests skip: with a docs/
# directory present, a page that is listed here and missing is a failure.
needs_docs = pytest.mark.skipif(
    not DOCS.is_dir(), reason="the docs are not shipped in the sdist, which is where this is running"
)

#: Pages whose snippets are run and compared with their pasted output.
PAGES = [
    "index.md",
    "getting-started.md",
    "limit-sets.md",
    "regulatory-notes.md",
    "data-provenance.md",
    "api/index.md",
]

OPENMC_PAGE = "openmc.md"

#: Every other page in the navigation, and why it is not in PAGES. Apart from
#: openmc.md these must hold no python block at all, which is checked, so a
#: snippet added to one of them forces it into PAGES.
NOT_RUN = {
    # Needs OpenMC, which the ordinary test environment does not have. Covered
    # by the two openmc.md tests at the bottom of this file instead.
    OPENMC_PAGE: "needs OpenMC",
    # Rust snippets only, which the crate's own doctests cover.
    "rust.md": "no python",
    # A mkdocstrings directive each, rendered from the docstrings: no snippets.
    "api/material.md": "no python",
    "api/clearance-index.md": "no python",
    "api/limits.md": "no python",
    "api/classify.md": "no python",
    "api/cooling.md": "no python",
    "api/decay.md": "no python",
    "api/nuclide.md": "no python",
    "api/openmc_interop.md": "no python",
}

OUTPUT_LANGUAGES = {"text"}
FENCE = re.compile(r"^(\s*)```(\S*)\s*$")
MARKER = re.compile(r"<!--\s*docs-test:\s*([a-z-]+)\s*-->")


@dataclass
class Block:
    language: str
    indent: str
    first: int  # index of the first body line
    last: int  # index one past the last body line
    marker: str | None

    def body(self, lines: list[str]) -> str:
        cut = len(self.indent)
        return "\n".join(
            line[cut:] if line.startswith(self.indent) else line.lstrip()
            for line in lines[self.first : self.last]
        )


def fenced_blocks(lines: list[str]) -> list[Block]:
    blocks = []
    i = 0
    while i < len(lines):
        opening = FENCE.match(lines[i])
        if not opening:
            i += 1
            continue
        end = i + 1
        while end < len(lines) and not FENCE.match(lines[end]):
            end += 1
        marker = None
        above = i - 1
        while above >= 0 and not lines[above].strip():
            above -= 1
        if above >= 0:
            found = MARKER.search(lines[above])
            marker = found.group(1) if found else None
        blocks.append(Block(opening.group(2), opening.group(1), i + 1, end, marker))
        i = end + 1
    return blocks


def read_blocks(page: str) -> tuple[list[str], list[Block]]:
    lines = (DOCS / page).read_text(encoding="utf-8").split("\n")
    return lines, fenced_blocks(lines)


def python_snippets(page: str) -> list[tuple[str, str]]:
    """``(where, source)`` for each python block of a page, in order."""
    lines, blocks = read_blocks(page)
    return [
        (f"{page}:{block.first}", block.body(lines))
        for block in blocks
        if block.language == "python"
    ]


def nav_pages() -> list[str]:
    """The markdown pages in the ``nav`` of mkdocs.yml.

    Read with a regular expression, so the tests need no YAML parser. The nav
    is the last top-level key that mentions a page, and everything after
    ``nav:`` up to the next top-level key is searched.
    """
    text = MKDOCS.read_text(encoding="utf-8")
    nav = re.search(r"^nav:[ \t]*\n((?:[ \t]+.*\n?|[ \t]*\n)*)", text, re.MULTILINE)
    assert nav, "mkdocs.yml has no nav section"
    return re.findall(r"(?<![\w./-])([\w./-]+\.md)\b", nav.group(1))


def tidy(text: str) -> str:
    return "\n".join(line.rstrip() for line in text.strip("\n").split("\n"))


def restore_shipped_sets(shipped: dict) -> None:
    """Undo a snippet that shadowed a shipped set, so later snippets see the data."""
    for name, original in shipped.items():
        if rmcf.get_limit_set(name) != original:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                rmcf.register_limit_set(original)


def check_page(page: str, regenerate: bool = False) -> list[str]:
    """Run one page's snippets and return a description of each mismatch."""
    path = DOCS / page
    lines, blocks = read_blocks(page)
    shipped = {name: rmcf.get_limit_set(name) for name in rmcf.limit_sets()}

    namespace = {"__name__": "__docs__"}
    replacements = []  # (output block, new text)
    problems = []
    for position, block in enumerate(blocks):
        if block.language != "python":
            continue
        where = f"{page}:{block.first}"
        printed = io.StringIO()
        with contextlib.redirect_stdout(printed):
            exec(compile(block.body(lines), where, "exec"), namespace)
        restore_shipped_sets(shipped)
        actual = tidy(printed.getvalue())

        if block.marker == "rendered":
            page_lines = {line.rstrip() for line in lines}
            missing = [line for line in actual.split("\n") if line and line not in page_lines]
            if missing:
                problems.append(
                    f"{where}: the page lacks these printed lines:\n" + "\n".join(missing)
                )
            continue

        following = blocks[position + 1] if position + 1 < len(blocks) else None
        if following is None or following.language not in OUTPUT_LANGUAGES:
            continue
        if following.marker == "skip-output":
            continue
        if tidy(following.body(lines)) != actual:
            if regenerate:
                replacements.append((following, actual))
            else:
                problems.append(
                    f"{where}: the pasted output is stale.\n--- page\n"
                    f"{tidy(following.body(lines))}\n--- actual\n{actual}"
                )

    if replacements:
        for block, actual in sorted(replacements, key=lambda item: -item[0].first):
            fresh = [block.indent + line if line else "" for line in actual.split("\n")]
            lines[block.first : block.last] = fresh
        path.write_text("\n".join(lines), encoding="utf-8")
    return problems


@needs_docs
@pytest.mark.parametrize("page", PAGES)
def test_doc_snippets_print_what_the_page_shows(page):
    assert (DOCS / page).is_file(), (
        f"docs/{page} is listed in PAGES but does not exist. If it was renamed, rename it here too"
    )
    run = subprocess.run(
        [sys.executable, __file__, page], capture_output=True, text=True, check=False
    )
    assert run.returncode == 0, run.stdout + run.stderr


@needs_docs
def test_every_page_in_the_navigation_is_accounted_for():
    """A page added to the site is either run here or excluded on purpose."""
    nav = nav_pages()
    assert len(nav) == len(set(nav)), "a page is in the mkdocs.yml nav twice"
    assert not set(PAGES) & set(NOT_RUN), "a page is in both PAGES and NOT_RUN"
    listed = set(PAGES) | set(NOT_RUN)
    assert set(nav) - listed == set(), "in the mkdocs.yml nav, but in neither PAGES nor NOT_RUN"
    assert listed - set(nav) == set(), "in PAGES or NOT_RUN, but not in the mkdocs.yml nav"
    on_disk = {path.relative_to(DOCS).as_posix() for path in DOCS.rglob("*.md")}
    assert on_disk - listed == set(), "a markdown file under docs/ that is not in the nav"


@needs_docs
@pytest.mark.parametrize("page", sorted(set(NOT_RUN) - {OPENMC_PAGE}))
def test_pages_that_are_not_run_have_nothing_to_run(page):
    assert (DOCS / page).is_file(), f"docs/{page} is listed in NOT_RUN but does not exist"
    assert python_snippets(page) == [], (
        f"docs/{page} has python snippets, so it belongs in PAGES and not in NOT_RUN"
    )


@needs_docs
def test_openmc_page_snippets_compile_and_import_real_names():
    """Without OpenMC, the least that can be said of the page's snippets.

    Each must be valid Python, and each name it imports from this package must
    exist, which is what a renamed function or a typo would break.
    """
    snippets = python_snippets(OPENMC_PAGE)
    assert snippets, "docs/openmc.md has no python snippets, which this test exists to check"
    for where, source in snippets:
        tree = ast.parse(source, where)
        compile(tree, where, "exec")
        for node in ast.walk(tree):
            if not isinstance(node, ast.ImportFrom) or node.module is None:
                continue
            if node.module.split(".")[0] != rmcf.__name__:
                continue
            module = importlib.import_module(node.module)
            for alias in node.names:
                assert hasattr(module, alias.name), f"{where}: {node.module} has no {alias.name}"


@needs_docs
@pytest.mark.openmc
def test_openmc_page_snippets_run_against_openmc(tmp_path, monkeypatch):
    """Every snippet on the page, executed against a real OpenMC depletion.

    The page's snippets are fragments of one workflow and are not written in
    the order they would run: the integrator that produces the results comes
    last, as advice. So they are run in workflow order, with the two things the
    page takes as given, an ``openmc_material`` and a depletion ``operator``,
    supplied here. The operator is the small hand-written one from
    test_openmc_depletion.py, which needs no nuclear data library.
    """
    openmc = pytest.importorskip("openmc", reason="OpenMC is not installed")
    import numpy as np
    import openmc.deplete
    import openmc.deplete.pool
    from test_openmc_depletion import CHAIN

    snippets = python_snippets(OPENMC_PAGE)

    def only(needle):
        found = [(where, source) for where, source in snippets if needle in source]
        assert len(found) == 1, f"expected one snippet on the page containing {needle!r}"
        return found[0]

    material_snippet = only("from_openmc_material(openmc_material)")
    integrator_snippet = only("integrator = ")
    series_snippet = only('openmc.deplete.Results("depletion_results.h5")')
    history_snippet = only("cooling_start=0")
    ordered = [material_snippet, integrator_snippet, series_snippet, history_snippet]
    assert sorted(ordered) == sorted(snippets), "a snippet on the page is not run by this test"

    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(openmc.deplete.pool, "USE_MULTIPROCESSING", False)
    (tmp_path / "chain.xml").write_text(CHAIN)
    used_before = set(openmc.Material.used_ids)
    try:
        # material_id=1 is what the page's snippets ask the results for.
        steel = openmc.Material(material_id=1, name="steel")
        steel.add_nuclide("Fe56", 0.084)
        steel.add_nuclide("Co59", 1e-4)
        steel.add_nuclide("Nb93", 1e-5)
        steel.set_density("atom/b-cm", 0.084 + 1e-4 + 1e-5)
        steel.volume = 10.0
        steel.depletable = True
        micro_xs = openmc.deplete.MicroXS(
            np.array([[[20.0]], [[1.0]]]), ["Co59", "Nb93"], ["(n,gamma)"]
        )
        operator = openmc.deplete.IndependentOperator(
            openmc.Materials([steel]),
            # Per unit source rate, so the page's 1e19 gives 1e13 n/cm2/s.
            [1.0e-6],
            [micro_xs],
            chain_file="chain.xml",
            normalization_mode="source-rate",
            reduce_chain_level=None,
        )
        namespace = {
            "__name__": "__docs__",
            "openmc_material": steel,
            "operator": operator,
            # The page imports openmc.deplete in an earlier snippet than the
            # integrator's, which here has to run before it.
            "openmc": openmc,
        }

        def run(snippet):
            where, source = snippet
            exec(compile(source, where, "exec"), namespace)

        run(material_snippet)
        run(integrator_snippet)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            # Writes depletion_results.h5 into the working directory, which is
            # where the next snippet reads it from.
            namespace["integrator"].integrate(output=False)
        run(series_snippet)
        run(history_snippet)
    finally:
        openmc.Material.used_ids.clear()
        openmc.Material.used_ids.update(used_before)

    material = namespace["material"]
    assert isinstance(material, rmcf.Material)
    assert material.name == "steel" and material.volume == 10.0
    # One irradiation step and six cooling steps in the page's integrator.
    series, history = namespace["series"], namespace["history"]
    assert len(series) == 7 and len(history) == 8
    assert next(iter(series)) == 0.0
    assert all(isinstance(step, rmcf.Material) for step in series.values())
    seconds = namespace["seconds"]
    assert seconds is None or seconds >= 0.0


if __name__ == "__main__":
    found = check_page(sys.argv[1], regenerate=bool(os.environ.get("DOCS_REGENERATE")))
    print("\n\n".join(found))
    sys.exit(1 if found else 0)
