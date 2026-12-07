"""Smoke tests of the generated plugins of the SBL applications.

Tier 1 (always on, offline, the 33 plugins of the 9 applications over 4 hosts):
For every application with a ``plugins/run_generator.sh`` and every target it
generates (``tkinter``/VMD, ``pyqt``/PyMOL, ``chimerax``, ``panel-ngljs``,
``panel-threejs``), the plugin is regenerated from its committed formal
specification (step 2) with the current generators and templates, then:

- every generated Python file must compile;
- ``cli_flags.json`` must give every flag of the specification as written, and
  ``output_dirs.json`` must match the ``isOutputDir`` markers;
- the generated ``WidgetBuilder.build_input_widgets()`` is executed (real Panel
  widgets for web; headless Qt/Tkinter shims for PyMOL, ChimeraX, and VMD), the
  form is filled, and the generated ``CmdService`` executes a stub CLI and stub
  post-analysis script end to end (plus ``run_update`` when the plugin defines
  an Update panel), checking ``sbl_command.txt``, verbatim CLI flags,
  host-specific ``--viewer`` dispatch, ChimeraX environment isolation, and
  post-analysis outputs.

In addition, an unconditional end-to-end test runs the full Step 1 -> Step 2 ->
Step 3 -> Panel form -> CLI -> post-analysis pipeline on a self-contained
Python CLI.

Tier 2 (conditional on the SBL programs and their Python modules being installed):
For the 6 fast SBL applications that ship compact demo datasets in the
repository (``Tripeptide_loop_closure``, ``Alpha_complex_of_molecular_model``,
``Space_filling_model_interface``, ``Space_filling_model_surface_volume``,
``Space_filling_model_interface_finder``, and ``Kpax``), the generated web
plugin is filled with demo data and executed end to end against the real SBL
executable and real post-analysis script.
"""

from __future__ import annotations

import json
import os
import re
import shutil
import stat
import subprocess
import sys
import types
from pathlib import Path

import pytest

AUTOCLIP = Path(__file__).resolve().parents[2]
SBL_ROOT = AUTOCLIP.parents[1]
sys.path.insert(0, str(AUTOCLIP / "python" / "SBL"))

from gui_generator_manager import GUIGeneratorManager  # noqa: E402

try:
    import tkinter as tk
except ImportError:  # Python built without Tk: the VMD cases are skipped
    tk = None

_OUTPUT_DIR_BASES = {"directory_output", "output_dir", "prefix_dir", "odir", "odpath"}
_EXPECTED_VIEWER = {
    "tkinter": "vmd",
    "pyqt": "pymol",
    "chimerax": "chimerax",
    "panel-ngljs": "ngl",
    "panel-threejs": "threejs",
}


def _applications() -> list[dict]:
    apps = []
    for script in sorted(SBL_ROOT.glob("*/*/plugins/run_generator.sh")):
        text = script.read_text(encoding="utf-8")
        specs = sorted((script.parent / "step2_formal_spec").glob("*.json"))
        formats = re.search(r'--formats "\$\{formats_override:-([^}]*)\}"', text)
        if not specs or not formats:
            continue
        apps.append({
            "name": script.parents[1].name,
            "spec": specs[0],
            "exe": re.search(r"--exe\s+(\S+)", text).group(1),
            "post": re.search(r"--post\s+(\S+)", text).group(1),
            "formats": formats.group(1).split(","),
        })
    return apps


APPS = _applications()
CASES = [(app, fmt) for app in APPS for fmt in app["formats"]]
WEB_CASES = [(app, fmt) for app, fmt in CASES if fmt.startswith("panel")]


def _case_id(case) -> str:
    app, fmt = case
    return f"{app['name']}-{fmt}"


def _spec_flags(spec: Path) -> set[str]:
    flags: set[str] = set()

    def walk(widgets):
        for w in widgets or []:
            if w.get("flag"):
                flags.add(w["flag"])
            walk(w.get("children"))

    walk(json.loads(spec.read_text(encoding="utf-8"))["window"]["children"])
    return flags


def _spec_update_flags(spec: Path) -> dict[str, str]:
    """Map update_* widget variables to their expected CLI flags."""
    updates: dict[str, str] = {}

    def walk(widgets):
        for w in widgets or []:
            var = w.get("widgetvariable")
            if var and str(var).startswith("update_") and w.get("flag"):
                updates[str(var)] = w["flag"]
            walk(w.get("children"))

    walk(json.loads(spec.read_text(encoding="utf-8"))["window"]["children"])
    return updates


def _spec_output_flags(spec: Path) -> set[str]:
    """Flags of the output-directory options (the widgets the tests point at run_out)."""
    flags: set[str] = set()

    def walk(widgets):
        for w in widgets or []:
            if w.get("flag") and _strip_index(str(w.get("widgetvariable") or "")) in _OUTPUT_DIR_BASES:
                flags.add(w["flag"])
            walk(w.get("children"))

    walk(json.loads(spec.read_text(encoding="utf-8"))["window"]["children"])
    return flags


def _generate(app: dict, fmt: str, tmp_path: Path, monkeypatch) -> Path:
    monkeypatch.setenv("SBL_DIR", str(SBL_ROOT))
    out = tmp_path / "plugin"
    manager = GUIGeneratorManager(
        ui_file=None, exe_name=app["exe"], plugin_title=app["name"], flags_file=None,
        post_script=app["post"], gui_format=fmt, output_folder=str(out),
        capture_env=False, spec_file=str(app["spec"]),
    )
    manager.run()
    return Path(manager.output_folder)


def _strip_index(key: str) -> str:
    head, sep, tail = key.rpartition("_")
    return head if sep and tail.isdigit() else key


def _marked_output_dirs(spec: Path) -> list[str]:
    keys: set[str] = set()

    def walk(widgets):
        for w in widgets or []:
            if w.get("flag") and w.get("entry_type") == "isOutputDir":
                keys.add(w["widgetvariable"])
            walk(w.get("children"))

    walk(json.loads(spec.read_text(encoding="utf-8"))["window"]["children"])
    return sorted(keys)


def _default_spec_flags(spec: Path) -> set[str]:
    """Flags that should appear in build_args() immediately from spec defaults."""
    flags: set[str] = set()

    def walk(widgets):
        for w in widgets or []:
            wtype = w.get("type")
            flag = w.get("flag")
            default = w.get("defaultvalue")
            if flag and not str(w.get("widgetvariable") or "").startswith("update_"):
                if wtype in ("Spinbox", "Combobox"):
                    if default not in (None, "", "[]") or wtype == "Combobox":
                        flags.add(flag)
                elif wtype == "Entry":
                    if default not in (None, "", "[]") and not any(
                        t in flag.lower() for t in ("file", "fpath", "fname")
                    ):
                        flags.add(flag)
                elif wtype == "Checkbox":
                    if default is True or (
                        isinstance(default, str)
                        and default.lower() in {"1", "true", "yes", "on", "y", "t"}
                    ):
                        flags.add(flag)
            walk(w.get("children"))

    walk(json.loads(spec.read_text(encoding="utf-8"))["window"]["children"])
    return flags


# ---------------------------------------------------------------------------
# Headless shims for desktop hosts (Tkinter/VMD, pymol.Qt/PyMOL, Qt/ChimeraX)
# ---------------------------------------------------------------------------
class _FakeStringVar(tk.StringVar if tk else object):
    """In-memory tk.StringVar subclass requiring no Tcl/Tk display server."""

    def __init__(self, master=None, value="", name=None):  # noqa: D401
        self._value = "" if value is None else str(value)

    def get(self) -> str:
        return self._value

    def set(self, value) -> None:
        self._value = "" if value is None else str(value)


class _FakeBooleanVar(tk.BooleanVar if tk else object):
    """In-memory tk.BooleanVar subclass requiring no Tcl/Tk display server."""

    def __init__(self, master=None, value=False, name=None):
        self._value = bool(value)

    def get(self) -> bool:
        return self._value

    def set(self, value) -> None:
        self._value = bool(value)


class _DummyTkWidget:
    """Headless stand-in for tk/ttk widgets created by generated VMD WidgetBuilder."""

    def __init__(self, *args, **kwargs):
        self._kwargs = kwargs
        self._callbacks = []

    def register(self, func):
        self._callbacks.append(func)
        return "vcmd"

    def winfo_children(self):
        return []

    def winfo_width(self):
        return 800

    def winfo_height(self):
        return 600

    def bbox(self, *args):
        return (0, 0, 800, 600)

    def __getattr__(self, _name):
        return lambda *a, **kw: None


def _make_fake_tk_modules():
    tk_proxy = types.ModuleType("tkinter")
    for attr in dir(tk):
        setattr(tk_proxy, attr, getattr(tk, attr))
    tk_proxy.StringVar = _FakeStringVar
    tk_proxy.BooleanVar = _FakeBooleanVar
    for name in (
        "Frame", "Canvas", "Label", "Entry", "Button", "Checkbutton",
        "Text", "Listbox", "Scrollbar", "Spinbox", "Toplevel", "Tk",
    ):
        setattr(tk_proxy, name, _DummyTkWidget)

    ttk_proxy = types.ModuleType("tkinter.ttk")
    for name in (
        "Frame", "Label", "Entry", "Spinbox", "Combobox", "Checkbutton",
        "Button", "Scrollbar", "Treeview", "Notebook", "Separator", "Style",
    ):
        setattr(ttk_proxy, name, _DummyTkWidget)
    return tk_proxy, ttk_proxy


class _FakeSignal:
    def __init__(self):
        self.slots = []

    def connect(self, slot):
        self.slots.append(slot)


class _FakeQtEnum(int):
    """Supports flat and nested PyQt5/PyQt6 enum lookups and bitwise flags."""

    def __getattr__(self, _name):
        return _FakeQtEnum(0)


class _FakeQtMeta(type):
    """Allow class-level Qt enum attribute lookups (e.g. ``QFont.Weight.Bold``)."""

    def __getattr__(cls, _name):
        return _FakeQtEnum(0)


class _FakeQtBase(metaclass=_FakeQtMeta):
    """Headless stand-in for Qt widgets/layouts created by PyMOL/ChimeraX WidgetBuilder."""

    def __init__(self, *args, **kwargs):
        self.clicked = _FakeSignal()
        self.stateChanged = _FakeSignal()
        self.textChanged = _FakeSignal()
        self.valueChanged = _FakeSignal()
        self.currentTextChanged = _FakeSignal()

    def __getattr__(self, _name):
        return lambda *a, **kw: None


class _FakeQLineEdit(_FakeQtBase):
    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self._text = args[0] if args and isinstance(args[0], str) else ""

    def text(self) -> str:
        return self._text

    def setText(self, val: str) -> None:
        self._text = "" if val is None else str(val)

    def clear(self) -> None:
        self._text = ""


class _FakeQCheckBox(_FakeQtBase):
    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self._checked = False

    def isChecked(self) -> bool:
        return self._checked

    def setChecked(self, val: bool) -> None:
        self._checked = bool(val)


class _FakeQAbstractSpinBox(_FakeQtBase):
    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self._val = 0

    def value(self):
        return self._val

    def setValue(self, val) -> None:
        self._val = val


class _FakeQSpinBox(_FakeQAbstractSpinBox):
    def setValue(self, val) -> None:
        self._val = int(val)


class _FakeQDoubleSpinBox(_FakeQAbstractSpinBox):
    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self._val = 0.0

    def setValue(self, val) -> None:
        self._val = float(val)


class _FakeQComboBox(_FakeQtBase):
    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self._items: list[str] = []
        self._current: str = ""

    def addItem(self, item: str) -> None:
        s = str(item)
        self._items.append(s)
        if not self._current:
            self._current = s

    def addItems(self, items) -> None:
        for it in items:
            self.addItem(it)

    def setCurrentText(self, text: str) -> None:
        self._current = str(text)

    def setCurrentIndex(self, idx: int) -> None:
        if 0 <= idx < len(self._items):
            self._current = self._items[idx]

    def currentText(self) -> str:
        return self._current


class _FakeQSizePolicy(_FakeQtBase):
    Expanding = 7
    Preferred = 5
    Minimum = 1
    Fixed = 0
    Maximum = 4
    Ignored = 13


class _FakeQFrame(_FakeQtBase):
    StyledPanel = 6
    NoFrame = 0
    Box = 1
    Panel = 2
    Sunken = 0x0030
    Raised = 0x0020
    Plain = 0x0010


def _install_fake_qt(monkeypatch, root_pkg: str) -> None:
    """Install headless fake Qt modules under ``pymol.Qt`` or ``Qt``."""
    qt_widgets = types.ModuleType(f"{root_pkg}.QtWidgets")
    qt_widgets.QWidget = _FakeQtBase
    qt_widgets.QScrollArea = _FakeQtBase
    qt_widgets.QLabel = _FakeQtBase
    qt_widgets.QLineEdit = _FakeQLineEdit
    qt_widgets.QPushButton = _FakeQtBase
    qt_widgets.QCheckBox = _FakeQCheckBox
    qt_widgets.QComboBox = _FakeQComboBox
    qt_widgets.QAbstractSpinBox = _FakeQAbstractSpinBox
    qt_widgets.QSpinBox = _FakeQSpinBox
    qt_widgets.QDoubleSpinBox = _FakeQDoubleSpinBox
    qt_widgets.QVBoxLayout = _FakeQtBase
    qt_widgets.QHBoxLayout = _FakeQtBase
    qt_widgets.QGridLayout = _FakeQtBase
    qt_widgets.QFrame = _FakeQFrame
    qt_widgets.QTextEdit = _FakeQtBase
    qt_widgets.QTableWidget = _FakeQtBase
    qt_widgets.QTableWidgetItem = _FakeQtBase
    qt_widgets.QSizePolicy = _FakeQSizePolicy
    qt_widgets.QLayout = _FakeQtBase
    qt_widgets.QTabWidget = _FakeQtBase
    qt_widgets.QHeaderView = _FakeQtBase

    qt_gui = types.ModuleType(f"{root_pkg}.QtGui")
    qt_gui.QFont = _FakeQtBase
    qt_gui.QPixmap = _FakeQtBase

    qt_core = types.ModuleType(f"{root_pkg}.QtCore")
    qt_core.Qt = _FakeQtEnum()

    qt_pkg = types.ModuleType(root_pkg)
    qt_pkg.QtWidgets = qt_widgets
    qt_pkg.QtGui = qt_gui
    qt_pkg.QtCore = qt_core

    if root_pkg == "pymol.Qt":
        pymol_pkg = types.ModuleType("pymol")
        pymol_pkg.Qt = qt_pkg
        monkeypatch.setitem(sys.modules, "pymol", pymol_pkg)
    monkeypatch.setitem(sys.modules, root_pkg, qt_pkg)
    monkeypatch.setitem(sys.modules, f"{root_pkg}.QtWidgets", qt_widgets)
    monkeypatch.setitem(sys.modules, f"{root_pkg}.QtGui", qt_gui)
    monkeypatch.setitem(sys.modules, f"{root_pkg}.QtCore", qt_core)


def _import_project(project: Path, fmt: str, monkeypatch):
    """Import a generated plugin's ``CmdService`` and ``WidgetBuilder``."""
    import_root = project / "src" if fmt == "chimerax" else project
    for name in [m for m in sys.modules if m == "mvp" or m.startswith("mvp.")]:
        monkeypatch.delitem(sys.modules, name)
    if fmt == "pyqt":
        _install_fake_qt(monkeypatch, "pymol.Qt")
    elif fmt == "chimerax":
        _install_fake_qt(monkeypatch, "Qt")

    monkeypatch.syspath_prepend(str(import_root))
    import mvp.services.cmd_service as cmd_mod  # noqa: WPS433
    import mvp.ui.widget_builders as wb_mod  # noqa: WPS433

    if fmt == "tkinter":
        tk_proxy, ttk_proxy = _make_fake_tk_modules()
        monkeypatch.setattr(wb_mod, "tk", tk_proxy)
        monkeypatch.setattr(wb_mod, "ttk", ttk_proxy)
        if hasattr(wb_mod, "Hovertip"):
            monkeypatch.setattr(wb_mod, "Hovertip", _DummyTkWidget)

    return cmd_mod.CmdService, wb_mod.WidgetBuilder


def _write_stub_scripts(tmp_path: Path, output_flags: set[str]) -> tuple[Path, Path]:
    """Create fast stub CLI and post-analysis scripts that record exact argv and outputs.

    The stub CLI writes where its output-directory option tells it, as a real CLI does.
    """
    stub_cli = tmp_path / "stub_cli.py"
    stub_cli.write_text(
        "#!/usr/bin/env python3\n"
        "import json, os, sys\n"
        "from pathlib import Path\n"
        "argv = sys.argv[1:]\n"
        f"out_flags = {sorted(output_flags)!r}\n"
        "out = next((argv[i + 1] for i, a in enumerate(argv[:-1]) if a in out_flags), None)\n"
        "if out is None:\n"
        "    sys.exit('no output directory option in: ' + ' '.join(argv))\n"
        "out = Path(out)\n"
        "out.mkdir(parents=True, exist_ok=True)\n"
        "(out / 'received_argv.json').write_text(\n"
        "    json.dumps({'argv': sys.argv[1:], 'pythonhome': os.environ.get('PYTHONHOME')}),\n"
        "    encoding='utf-8',\n"
        ")\n"
        "print('stub cli ok')\n",
        encoding="utf-8",
    )
    stub_cli.chmod(stub_cli.stat().st_mode | stat.S_IEXEC)

    stub_post = tmp_path / "stub_post.py"
    stub_post.write_text(
        "#!/usr/bin/env python3\n"
        "import argparse, json\n"
        "from pathlib import Path\n"
        "p = argparse.ArgumentParser(description='Stub post-analysis supporting all viewers')\n"
        "p.add_argument('-d', required=True)\n"
        "p.add_argument('-p', required=True)\n"
        "p.add_argument('--viewer', choices=['vmd', 'pymol', 'chimerax', 'ngl', 'threejs'], default='ngl')\n"
        "args, extra = p.parse_known_args()\n"
        "base = Path(args.d); post = Path(args.p)\n"
        "assert (base / 'received_argv.json').is_file(), f'missing CLI output in {base}'\n"
        "post.mkdir(parents=True, exist_ok=True)\n"
        "(post / 'post_check.json').write_text(\n"
        "    json.dumps({'viewer': args.viewer, 'extra': extra}), encoding='utf-8'\n"
        ")\n"
        "(post / 'outputText1.txt').write_text(f'viewer={args.viewer}\\n', encoding='utf-8')\n",
        encoding="utf-8",
    )
    stub_post.chmod(stub_post.stat().st_mode | stat.S_IEXEC)
    return stub_cli, stub_post


def _set_widget_value(widget, value: str, fmt: str) -> None:
    if fmt == "tkinter":
        widget.set(value)
    elif fmt in ("pyqt", "chimerax"):
        if hasattr(widget, "setText"):
            widget.setText(value)
    else:
        widget.value = value


# ---------------------------------------------------------------------------
# Tier 1: All 33 generated plugins (9 apps x 4 hosts), offline
# ---------------------------------------------------------------------------
def test_applications_are_discovered():
    assert len(APPS) >= 9
    assert len(CASES) >= 33


@pytest.mark.parametrize("case", CASES, ids=_case_id)
def test_generated_plugin_compiles_and_keeps_the_flags(case, tmp_path, monkeypatch):
    app, fmt = case
    project = _generate(app, fmt, tmp_path, monkeypatch)

    sources = sorted(project.rglob("*.py"))
    assert sources, "no Python file generated"
    for source in sources:
        compile(source.read_text(encoding="utf-8"), str(source), "exec")

    cli_flags_file = next(project.rglob("mvp/services/cli_flags.json"))
    recorded = set(json.loads(cli_flags_file.read_text(encoding="utf-8")).values())
    assert _spec_flags(app["spec"]) <= recorded

    output_dirs = json.loads(cli_flags_file.with_name("output_dirs.json").read_text(encoding="utf-8"))
    assert output_dirs == _marked_output_dirs(app["spec"])


@pytest.mark.parametrize("case", CASES, ids=_case_id)
def test_generated_plugin_form_run_and_outputs(case, tmp_path, monkeypatch):
    """Tier 1 smoke test for every tool and host (all 33 plugins):

    Instantiates the generated WidgetBuilder, populates the output directory
    (and any Update widget), runs the generated CmdService against a stub CLI
    and stub post-analysis script, and checks command flags, viewer dispatch,
    environment isolation (ChimeraX), outputs, and update execution.
    """
    app, fmt = case
    if fmt.startswith("panel"):
        pytest.importorskip("panel")
    if fmt == "tkinter" and tk is None:
        pytest.skip("Tk not available")

    project = _generate(app, fmt, tmp_path, monkeypatch)
    CmdService, WidgetBuilder = _import_project(project, fmt, monkeypatch)

    # 1. Build real generated form widgets
    builder = WidgetBuilder()
    if fmt.startswith("panel"):
        widgets, _ = builder.build_input_widgets()
    elif fmt == "tkinter":
        builder.build_input_widgets(_DummyTkWidget())
        widgets = builder.vars
    else:
        builder.build_input_widgets(_FakeQtBase())
        widgets = builder.vars

    assert widgets, f"no widgets built for {app['name']} ({fmt})"

    # 2. Check default build_args() before overriding any field
    cmd_svc = CmdService(tmp_path / "uploads") if fmt.startswith("panel") else CmdService()
    default_args = cmd_svc.build_args(widgets)
    used_default = {
        a for a in default_args if a.startswith("-") and not re.fullmatch(r"-?\d+(\.\d+)?", a)
    }
    spec_flags = _spec_flags(app["spec"])
    assert used_default <= spec_flags
    assert _default_spec_flags(app["spec"]) <= used_default

    # 3. Point output directory inside tmp_path and fill update widgets if present
    run_out = tmp_path / "run_out"
    for key, widget in widgets.items():
        if _strip_index(key) in _OUTPUT_DIR_BASES:
            _set_widget_value(widget, str(run_out), fmt)

    update_flags = _spec_update_flags(app["spec"])
    for ukey in update_flags:
        if ukey in widgets:
            _set_widget_value(widgets[ukey], "42", fmt)

    if fmt == "chimerax":
        # Verify ChimeraX drops embedded-Python variables before spawning tools.
        monkeypatch.setenv("PYTHONHOME", "/fake/chimerax/python")

    stub_cli, stub_post = _write_stub_scripts(tmp_path, _spec_output_flags(app["spec"]))
    cli_cmd = f"{sys.executable} {stub_cli}"
    post_cmd = f"{sys.executable} {stub_post}"

    # 4. Run main CLI + post-analysis through the generated CmdService
    run = cmd_svc.run_main_and_maybe_post(cli_cmd, widgets, post_cmd)
    assert run["result"].returncode == 0, run["result"].stderr
    assert run["post_dir"] is not None
    if "post_result" in run:
        assert run["post_result"] is not None and run["post_result"].returncode == 0
    assert (run_out / "sbl_command.txt").is_file()

    cli_record = json.loads((run_out / "received_argv.json").read_text(encoding="utf-8"))
    received_flags = {
        a for a in cli_record["argv"] if a.startswith("-") and not re.fullmatch(r"-?\d+(\.\d+)?", a)
    }
    assert received_flags <= spec_flags
    assert _default_spec_flags(app["spec"]) <= received_flags
    if fmt == "chimerax":
        assert cli_record["pythonhome"] is None

    post_dir = Path(run["post_dir"])
    post_record = json.loads((post_dir / "post_check.json").read_text(encoding="utf-8"))
    assert post_record["viewer"] == _EXPECTED_VIEWER[fmt]
    assert (post_dir / "outputText1.txt").read_text(encoding="utf-8").strip() == f"viewer={_EXPECTED_VIEWER[fmt]}"

    # 5. Run Update analysis for every plugin with an Update panel
    if update_flags:
        upd = cmd_svc.run_update(post_cmd, widgets)
        assert upd["result"].returncode == 0, upd["result"].stderr
        upd_record = json.loads((Path(upd["post_dir"]) / "post_check.json").read_text(encoding="utf-8"))
        assert upd_record["viewer"] == _EXPECTED_VIEWER[fmt]
        for expected_flag in update_flags.values():
            assert expected_flag in upd_record["extra"]
        assert "42" in upd_record["extra"]


def test_vmd_cmd_service_skips_post_when_input_only(tmp_path, monkeypatch):
    """Input-only VMD plugin (post_script='') must run without invoking run_post."""
    import importlib.util

    if tk is None:
        pytest.skip("Tk not available")

    vmd_cmd = AUTOCLIP / "template_files" / "vmd" / "mvp" / "services" / "cmd_service.py"
    spec = importlib.util.spec_from_file_location("vmd_cmd_smoke", vmd_cmd)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)

    tool = tmp_path / "ok.py"
    tool.write_text("print('ok')\n", encoding="utf-8")
    res = mod.CmdService().run_main_and_maybe_post(
        f"{sys.executable} {tool}",
        {"output_dir_0": _FakeStringVar(value=str(tmp_path / "run_out"))},
        post_script="",
    )
    assert res["result"].returncode == 0
    assert res["post_dir"] is None and res["post_result"] is None


def test_toy_python_cli_web_plugin_end_to_end(tmp_path, monkeypatch):
    """Always-on end-to-end test: Step 1 -> Step 2 -> Step 3 -> form -> CLI -> post-analysis."""
    pytest.importorskip("panel")

    monkeypatch.setenv("SBL_DIR", str(SBL_ROOT))
    monkeypatch.chdir(tmp_path)
    ui = tmp_path / "layout.ui"
    ui.write_text(
        '<?xml version="1.0" encoding="UTF-8"?>\n'
        '<ui version="4.0"><class>Form</class>'
        '<widget class="QWidget" name="Form">'
        '<property name="geometry"><rect><x>0</x><y>0</y><width>600</width><height>400</height></rect></property>'
        '<widget class="QWidget" name="inputPanel">'
        '<property name="geometry"><rect><x>10</x><y>10</y><width>280</width><height>380</height></rect></property>'
        '</widget>'
        '<widget class="QTextEdit" name="outputText1">'
        '<property name="geometry"><rect><x>300</x><y>10</y><width>280</width><height>380</height></rect></property>'
        '</widget></widget></ui>\n',
        encoding="utf-8",
    )
    cli = tmp_path / "toy_cli.py"
    cli.write_text(
        "#!/usr/bin/env python3\n"
        "import argparse, json\n"
        "from pathlib import Path\n"
        "p = argparse.ArgumentParser(description='Toy stats')\n"
        "p.add_argument('--scale', type=float, default=2.0)\n"
        "p.add_argument('--mode', choices=['sum', 'mean'], default='sum')\n"
        "p.add_argument('--output-dir', required=True)\n"
        "a = p.parse_args()\n"
        "out = Path(a.output_dir); out.mkdir(parents=True, exist_ok=True)\n"
        "val = 6.0 * a.scale if a.mode == 'sum' else 2.0 * a.scale\n"
        "(out / 'raw.json').write_text(json.dumps({'mode': a.mode, 'result': val}))\n",
        encoding="utf-8",
    )
    cli.chmod(cli.stat().st_mode | stat.S_IEXEC)

    post = tmp_path / "toy_post.py"
    post.write_text(
        "#!/usr/bin/env python3\n"
        "import argparse, json\n"
        "from pathlib import Path\n"
        "p = argparse.ArgumentParser()\n"
        "p.add_argument('-d', required=True); p.add_argument('-p', required=True)\n"
        "p.add_argument('--viewer', default='ngl')\n"
        "a = p.parse_args()\n"
        "d = json.loads((Path(a.d) / 'raw.json').read_text())\n"
        "(Path(a.p) / 'outputText1.txt').write_text(f\"{d['mode']}={d['result']:.1f}\\n\")\n",
        encoding="utf-8",
    )
    post.chmod(post.stat().st_mode | stat.S_IEXEC)

    flags = tmp_path / "selected_flags.txt"
    flags.write_text("--scale\n--mode\n--output-dir,,,isOutputDir\n", encoding="utf-8")

    out = tmp_path / "web_plugin"
    manager = GUIGeneratorManager(
        ui_file=str(ui), exe_name=str(cli), plugin_title="ToyStats",
        flags_file=str(flags), post_script=str(post),
        gui_format="panel-threejs", output_folder=str(out), capture_env=False,
    )
    manager.run()

    CmdService, WidgetBuilder = _import_project(Path(manager.output_folder), "panel-threejs", monkeypatch)
    widgets, _ = WidgetBuilder().build_input_widgets()
    widgets["scale_0"].value = 3.0
    widgets["mode_0"].value = "mean"
    widgets["output_dir_0"].value = str(tmp_path / "run_out")

    run = CmdService(tmp_path / "uploads").run_main_and_maybe_post(str(cli), widgets, str(post))
    assert run["result"].returncode == 0, run["result"].stderr
    assert (Path(run["post_dir"]) / "outputText1.txt").read_text(encoding="utf-8").strip() == "mean=6.0"


# ---------------------------------------------------------------------------
# Tier 2: Real SBL executables + real post-analysis scripts (when on PATH)
# ---------------------------------------------------------------------------
def _upload(widget, path: Path) -> None:
    widget.filename = path.name
    widget.value = path.read_bytes()


SBL_E2E_SPECS = [
    {
        "app": "Tripeptide_loop_closure",
        "format": "panel-ngljs",
        "files": {
            "filename_0": SBL_ROOT / "Core/Tripeptide_loop_closure/demos/Tripeptide_loop_closure/data/1vfb.pdb",
        },
        "values": {"load_chains_0": "A", "resids_0": "11-13-15"},
        "out_key": "odir_0",
        "cmd_contains": ["--load-chains A", "--resids 11-13-15"],
        "out_globs": ["*-solution-*.pdb"],
        "post_files": ["1.json"],
    },
    {
        "app": "Alpha_complex_of_molecular_model",
        "format": "panel-threejs",
        "files": {
            "filename_0": SBL_ROOT / "Core/Alpha_complex_of_molecular_model/data/1vfb.pdb",
        },
        "values": {"alpha_0": "0", "__triangles": True},
        "out_key": "directory_output_0",
        "cmd_contains": ["--alpha 0", "--triangles"],
        "out_globs": [],
        "post_files": ["1.json", "outputText1.txt"],
    },
    {
        "app": "Space_filling_model_interface",
        "format": "panel-ngljs",
        "files": {
            "filename_0": SBL_ROOT / "Applications/Space_filling_model_interface/demos/Space_filling_model_interface/data/1vfb.pdb",
        },
        "values": {"partners_0": "AB", "partners_1": "C"},
        "out_key": "directory_output_0",
        "cmd_contains": ["--partners AB", "--partners C"],
        "out_globs": [],
        "post_files": ["outputText1.txt", "outputTable1.csv", "1.json"],
    },
    {
        "app": "Space_filling_model_surface_volume",
        "format": "panel-ngljs",
        "files": {
            "filename_0": SBL_ROOT / "Applications/Space_filling_model_surface_volume/demos/Space_filling_model_surface_volume/data/1vfb.pdb",
        },
        "values": {"sampling_epsilon_0": "1"},
        "out_key": "directory_output_0",
        "cmd_contains": ["--sampling-epsilon 1"],
        "out_globs": [],
        "post_files": ["outputText1.txt", "outputTable1.csv"],
    },
    {
        "app": "Space_filling_model_interface_finder",
        "format": "panel-ngljs",
        "files": {
            "filename_0": SBL_ROOT / "Applications/Space_filling_model_interface_finder/demos/Space_filling_model_interface_finder/data/1vfb.pdb",
        },
        "values": {},
        "out_key": "directory_output_0",
        "cmd_contains": ["--filename"],
        "out_globs": [],
        "post_files": ["outputText1.txt", "1.json"],
    },
    {
        "app": "Kpax",
        "format": "panel-ngljs",
        "files": {
            "filename_0": SBL_ROOT / "Applications/Kpax/demos/Kpax/data/1anx.pdb",
            "filename_1": SBL_ROOT / "Applications/Kpax/demos/Kpax/data/1avr.pdb",
        },
        "values": {"load_chains_0": "A", "load_chains_1": "A"},
        "out_key": "directory_output_0",
        "cmd_contains": ["--load-chains A"],
        "out_globs": [],
        "post_files": ["outputText1.txt", "outputText2.txt", "1.json"],
    },
]


def _use_installed_sbl_modules(post: str, monkeypatch) -> None:
    """Use the installed SBL environment, as a deployed web plugin does.

    The post-analysis scripts run with the ``python3`` next to them (first on PATH)
    and import their services (``kpax_post_analysis_services``, ...) as top-level
    modules from ``site-packages/SBL``.
    """
    bin_dir = Path(shutil.which(post)).resolve().parent
    python = bin_dir / "python3"
    if not python.exists():
        return
    monkeypatch.setenv("PATH", os.pathsep.join([str(bin_dir), os.environ.get("PATH", "")]))
    purelib = subprocess.run(
        [str(python), "-c", "import sysconfig; print(sysconfig.get_paths()['purelib'])"],
        capture_output=True, text=True, timeout=60,
    ).stdout.strip()
    modules = Path(purelib) / "SBL"
    if purelib and modules.is_dir():
        paths = [str(modules)] + [p for p in os.environ.get("PYTHONPATH", "").split(os.pathsep) if p]
        monkeypatch.setenv("PYTHONPATH", os.pathsep.join(paths))


@pytest.mark.parametrize("e2e", SBL_E2E_SPECS, ids=[s["app"] for s in SBL_E2E_SPECS])
def test_sbl_web_plugin_runs_end_to_end(e2e, tmp_path, monkeypatch):
    """Tier 2: Fill a real SBL web plugin with demo inputs and check real CLI + post outputs."""
    pytest.importorskip("panel")
    app = next((a for a in APPS if a["name"] == e2e["app"]), None)
    if app is None or not shutil.which(app["exe"]) or not shutil.which(app["post"]):
        pytest.skip(f"SBL programs for {e2e['app']} not on PATH")
    for demo_path in e2e["files"].values():
        if not demo_path.is_file():
            pytest.skip(f"Demo input missing: {demo_path}")
    _use_installed_sbl_modules(app["post"], monkeypatch)
    probe = subprocess.run([app["post"], "-h"], capture_output=True, text=True, timeout=120)
    if probe.returncode != 0:
        reason = (probe.stderr.strip().splitlines() or ["no message"])[-1]
        pytest.skip(f"{app['post']} cannot start in this environment: {reason}")

    project = _generate(app, e2e["format"], tmp_path, monkeypatch)
    CmdService, WidgetBuilder = _import_project(project, e2e["format"], monkeypatch)

    widgets, _ = WidgetBuilder().build_input_widgets()
    for key, demo_path in e2e["files"].items():
        _upload(widgets[key], demo_path)
    for key, val in e2e["values"].items():
        widgets[key].value = val
    widgets[e2e["out_key"]].value = str(tmp_path / "run")

    run = CmdService(tmp_path / "uploads").run_main_and_maybe_post(app["exe"], widgets, app["post"])

    assert run["result"].returncode == 0, run["result"].stderr
    output_dir = Path(run["output_dir"])
    command = (output_dir / "sbl_command.txt").read_text(encoding="utf-8")
    for snippet in e2e["cmd_contains"]:
        assert snippet in command
    for pattern in e2e["out_globs"]:
        assert sorted(output_dir.glob(pattern)), f"expected {pattern} in {output_dir}"
    post_dir = Path(run["post_dir"])
    for fname in e2e["post_files"]:
        assert (post_dir / fname).is_file(), f"expected {fname} in {post_dir}"
