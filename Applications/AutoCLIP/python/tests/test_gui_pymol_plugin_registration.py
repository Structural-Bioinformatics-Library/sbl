"""Regression tests for generated PyMOL plugin registration."""

from __future__ import annotations

import ast
import importlib.util
import sys
import types
from pathlib import Path

import pytest


PLUGIN_ROOT = Path(__file__).resolve().parents[2]
PYMOL_TEMPLATE = PLUGIN_ROOT / "template_files" / "pymol"


def test_pymol_template_title_uses_generated_window_title() -> None:
    source_path = PYMOL_TEMPLATE / "gui.py"
    tree = ast.parse(source_path.read_text(encoding="utf-8"), filename=str(source_path))
    assignment = next(
        node
        for node in tree.body
        if isinstance(node, ast.Assign)
        and any(isinstance(target, ast.Name) and target.id == "PLUGIN_TITLE" for target in node.targets)
    )

    class GeneratedConfig:
        window_title = "ToyStats GUI"

        @classmethod
        def discover(cls):
            return cls()

    namespace = {"PyMolConfig": GeneratedConfig}
    exec(compile(ast.Module(body=[assignment], type_ignores=[]), str(source_path), "exec"), namespace)

    assert namespace["PLUGIN_TITLE"] == "ToyStats GUI"


def test_pymol_menu_uses_generated_window_title(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    package_name = f"generated_plugin_{tmp_path.name.replace('-', '_')}"
    package_dir = tmp_path / package_name
    (package_dir / "mvp").mkdir(parents=True)
    (package_dir / "__init__.py").write_text(
        (PYMOL_TEMPLATE / "__init__.py").read_text(encoding="utf-8"),
        encoding="utf-8",
    )
    (package_dir / "mvp" / "__init__.py").write_text("", encoding="utf-8")
    (package_dir / "mvp" / "config.py").write_text(
        "class PyMolConfig:\n"
        '    window_title = "ToyStats GUI"\n'
        "\n"
        "    @classmethod\n"
        "    def discover(cls):\n"
        "        return cls()\n",
        encoding="utf-8",
    )

    registrations = []
    pymol_module = types.ModuleType("pymol")
    plugins_module = types.ModuleType("pymol.plugins")
    plugins_module.addmenuitemqt = (
        lambda label, callback: registrations.append((label, callback))
    )
    pymol_module.plugins = plugins_module
    monkeypatch.setitem(sys.modules, "pymol", pymol_module)
    monkeypatch.setitem(sys.modules, "pymol.plugins", plugins_module)

    gui_module = types.ModuleType(f"{package_name}.gui")
    gui_module.PLUGIN_TITLE = "ToyStats GUI"
    gui_module.show_plugin_gui = lambda: None
    monkeypatch.setitem(sys.modules, gui_module.__name__, gui_module)

    spec = importlib.util.spec_from_file_location(
        package_name,
        package_dir / "__init__.py",
        submodule_search_locations=[str(package_dir)],
    )
    assert spec is not None and spec.loader is not None
    plugin_module = importlib.util.module_from_spec(spec)
    monkeypatch.setitem(sys.modules, package_name, plugin_module)
    spec.loader.exec_module(plugin_module)

    plugin_module.__init_plugin__()

    assert registrations == [("ToyStats GUI", gui_module.show_plugin_gui)]
