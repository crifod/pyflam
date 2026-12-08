"""The package version is declared in three places; they must agree.

v0.2.0 shipped with pyproject.toml at 0.2.0 while pyflam.__version__ and
pyflam_gui.__version__ still said 0.2.0.dev0, so tools reading either one saw a
different release.
"""
import re
import tomllib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def _dunder(path):
    m = re.search(r'^__version__\s*=\s*"([^"]+)"', (ROOT / path).read_text(), re.M)
    assert m, f"no __version__ in {path}"
    return m.group(1)


def test_version_is_the_same_everywhere():
    project = tomllib.loads((ROOT / "pyproject.toml").read_text())["project"]["version"]
    assert _dunder("src/pyflam/__init__.py") == project
    assert _dunder("pyflam_gui/__init__.py") == project
