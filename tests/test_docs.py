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
"""

from __future__ import annotations

import contextlib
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

DOCS = Path(__file__).resolve().parents[1] / "docs"

# openmc.md needs OpenMC, which the ordinary test environment does not have.
PAGES = [
    "index.md",
    "getting-started.md",
    "limit-sets.md",
    "regulatory-notes.md",
    "data-provenance.md",
]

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
    lines = path.read_text(encoding="utf-8").split("\n")
    blocks = fenced_blocks(lines)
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


@pytest.mark.parametrize("page", PAGES)
def test_doc_snippets_print_what_the_page_shows(page):
    if not (DOCS / page).is_file():
        pytest.skip("the docs are not shipped in the sdist, which is where this is running")
    run = subprocess.run(
        [sys.executable, __file__, page], capture_output=True, text=True, check=False
    )
    assert run.returncode == 0, run.stdout + run.stderr


if __name__ == "__main__":
    found = check_page(sys.argv[1], regenerate=bool(os.environ.get("DOCS_REGENERATE")))
    print("\n\n".join(found))
    sys.exit(1 if found else 0)
