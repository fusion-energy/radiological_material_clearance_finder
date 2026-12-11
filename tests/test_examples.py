"""The scripts in examples/ run, and print something.

They are what a new user copies from, and nothing else executes them, so an API
change that broke one would otherwise go unnoticed until someone tried it. Each
runs in its own interpreter, exactly as ``python examples/<name>.py`` would.

The sdist carries examples/ (see ``[tool.maturin] include`` in pyproject.toml),
so this runs there too. It skips only if the directory is absent altogether.
"""
import subprocess
import sys
from pathlib import Path

import pytest

EXAMPLES = Path(__file__).resolve().parents[1] / "examples"
SCRIPTS = sorted(EXAMPLES.glob("*.py"))

needs_examples = pytest.mark.skipif(
    not EXAMPLES.is_dir(), reason="there is no examples/ directory next to the tests"
)


@needs_examples
def test_there_are_examples_to_run():
    """An empty parametrisation below would pass by running nothing."""
    assert SCRIPTS, f"{EXAMPLES} holds no scripts"
    assert EXAMPLES / "activated_steel.py" in SCRIPTS


@needs_examples
@pytest.mark.parametrize("script", SCRIPTS, ids=lambda path: path.name)
def test_example_runs_and_prints(script, tmp_path):
    run = subprocess.run(
        [sys.executable, str(script)],
        capture_output=True,
        text=True,
        check=False,
        # Somewhere empty, so an example cannot lean on the checkout around it.
        cwd=tmp_path,
        timeout=300,
    )
    assert run.returncode == 0, run.stdout + run.stderr
    assert run.stdout.strip(), f"{script.name} printed nothing"
