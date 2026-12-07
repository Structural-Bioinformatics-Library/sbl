"""Each template ships a requirements.txt covering its third-party imports."""

from __future__ import annotations

import ast
import re
import sys
from pathlib import Path

import pytest


TEMPLATES = Path(__file__).resolve().parents[2] / "template_files"
FORMATS = ["web-ngljs", "web-threejs", "pyqt6", "vmd", "pymol", "chimerax"]

# Import name -> distribution name, when they differ.
DIST_NAMES = {"fitz": "pymupdf", "PIL": "pillow"}
# Local to the template, or provided by the host application.
LOCAL = {"mvp"}
PROVIDED_BY_HOST = {
    "pyqt6": {"pymol"},  # optional embedded PyMOL view
    "pymol": {"pymol"},
    "chimerax": {"chimerax", "Qt", "numpy", "pillow"},
}


def _third_party_imports(root: Path) -> set[str]:
    names: set[str] = set()
    for path in root.rglob("*.py"):
        tree = ast.parse(path.read_text(encoding="utf-8"))
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                names.update(alias.name.split(".")[0] for alias in node.names)
            elif isinstance(node, ast.ImportFrom) and node.level == 0 and node.module:
                names.add(node.module.split(".")[0])
    names -= set(sys.stdlib_module_names) | {"__future__"}
    return {DIST_NAMES.get(name, name) for name in names}


def _requirements(path: Path) -> set[str]:
    reqs = set()
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.split("#", 1)[0].strip()
        if line:
            reqs.add(re.split(r"[<>=!~ ;\[]", line, maxsplit=1)[0].lower())
    return reqs


@pytest.mark.parametrize("fmt", FORMATS)
def test_template_requirements_cover_imports(fmt: str) -> None:
    root = TEMPLATES / fmt
    requirements = root / "requirements.txt"
    assert requirements.is_file()

    needed = _third_party_imports(root) - LOCAL - PROVIDED_BY_HOST.get(fmt, set())
    missing = {name for name in needed if name.lower() not in _requirements(requirements)}
    assert not missing, f"{fmt}/requirements.txt misses {sorted(missing)}"
