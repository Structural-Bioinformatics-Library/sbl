"""Tests for the ChimeraX target of AutoCLIP (generator, bundle template, services)."""

from __future__ import annotations

import ast
import importlib.util
import json
import os
import sys
import sysconfig
import tomllib
import types
from pathlib import Path

import pytest


PLUGIN_ROOT = Path(__file__).resolve().parents[2]
SBL_PYTHON = PLUGIN_ROOT / "python" / "SBL"
CHIMERAX_TEMPLATE = PLUGIN_ROOT / "template_files" / "chimerax"
VORLUME_SPEC = (
    PLUGIN_ROOT.parent / "Space_filling_model_surface_volume" / "plugins" / "step2_formal_spec" / "Vorlume_gui.json"
)

if str(SBL_PYTHON) not in sys.path:
    sys.path.insert(0, str(SBL_PYTHON))

from gui_codegen_chimerax import GeneratorChimeraX  # noqa: E402
from gui_json_schema import ParseGUI  # noqa: E402


def _generator(env=None) -> GeneratorChimeraX:
    gui = ParseGUI.parse_gui(json.loads(VORLUME_SPEC.read_text(encoding="utf-8")))
    return GeneratorChimeraX(
        gui,
        "sbl-vorlume-pdb.exe",
        "vorlume_pdb_plugin_post_analysis.py",
        template_folder=CHIMERAX_TEMPLATE,
        env=env if env is not None else {"PATH": "/opt/sbl/bin:/usr/bin", "CONDA_PREFIX": "/opt/sbl", "HOME": "/home/x"},
    )


def test_generated_files_are_bundle_relative() -> None:
    codes = _generator().generate_codes()
    assert set(codes) == {"src/mvp/config.py", "src/mvp/ui/widget_builders.py", "pyproject.toml"}
    for name, code in codes.items():
        if name.endswith(".py"):
            ast.parse(code, filename=name)


def test_config_records_executable_and_environment(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    gen = _generator()
    config = gen.generate_codes()["src/mvp/config.py"]
    assert "exe_name: str = 'sbl-vorlume-pdb.exe'" in config
    assert "post_script: str = 'vorlume_pdb_plugin_post_analysis.py'" in config
    assert f"window_title: str = '{gen.window_title}'" in config
    path = tmp_path / "config.py"
    path.write_text(config, encoding="utf-8")
    spec = importlib.util.spec_from_file_location("cx_generated_config", path)
    module = importlib.util.module_from_spec(spec)
    monkeypatch.setitem(sys.modules, spec.name, module)
    spec.loader.exec_module(module)
    cfg = module.ChimeraXConfig.discover()
    assert cfg.viewer == "chimerax"
    # Only the selected variables are captured.
    assert cfg.env_overrides == {"PATH": "/opt/sbl/bin:/usr/bin", "CONDA_PREFIX": "/opt/sbl"}


def test_pyproject_names_bundle_and_tool_after_window_title() -> None:
    gen = _generator()
    data = tomllib.loads(gen.generate_codes()["pyproject.toml"])
    assert data["project"]["name"] == gen.bundle_name()
    assert data["project"]["name"].startswith("ChimeraX-SBL")
    assert "_" not in data["project"]["name"]
    tools = data["tool"]["chimerax"]["tool"]
    assert list(tools) == [gen.tool_name()]
    assert tools[gen.tool_name()]["category"] == "SBL"
    assert "sbl-vorlume-pdb.exe" in data["project"]["description"]


def test_bundle_name_is_camel_case_of_title() -> None:
    gen = _generator()
    gen.window_title = "vorlume-pdb GUI (v2)"
    assert gen.bundle_name() == "ChimeraX-SBLVorlumePdbGUIV2"


def test_template_uses_chimerax_qt_bindings_only() -> None:
    for path in CHIMERAX_TEMPLATE.rglob("*.py"):
        text = path.read_text(encoding="utf-8")
        ast.parse(text, filename=str(path))
        assert "import pymol" not in text and "from pymol" not in text, path
        assert "PyQt6" not in text, path


def test_codegen_dispatches_chimerax(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    from gui_codegen import CodeGenerator

    monkeypatch.setenv("SBL_DIR", str(PLUGIN_ROOT.parents[1]))
    spec = tmp_path / "spec.json"
    spec.write_text(VORLUME_SPEC.read_text(encoding="utf-8"), encoding="utf-8")
    codes = CodeGenerator.generate_codes(str(spec), "chimerax", "sbl-vorlume-pdb.exe", "")
    assert "pyproject.toml" in codes


def test_cli_accepts_chimerax_format() -> None:
    script = PLUGIN_ROOT / "scripts" / "sbl-autoclip.py"
    spec = importlib.util.spec_from_file_location("sbl_autoclip_cli_cx", script)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    cli = module.AutoCLIPCLI(["--ui", "l.ui", "--exe", "x", "--flags", "f.txt", "--format", "chimerax"])
    assert cli.parse_args().format == ["chimerax"]
    assert cli._default_outdir_for_format("chimerax") == "chimerax"


# --- services (run with a stub of ChimeraX's Qt package) -------------------------

def _load_service(monkeypatch: pytest.MonkeyPatch, name: str):
    qt = types.ModuleType("Qt")
    widgets = types.ModuleType("Qt.QtWidgets")
    for cls in ("QLineEdit", "QCheckBox", "QComboBox", "QAbstractSpinBox", "QMessageBox",
                "QDialog", "QVBoxLayout", "QTextEdit"):
        setattr(widgets, cls, type(cls, (), {}))
    qt.QtWidgets = widgets
    monkeypatch.setitem(sys.modules, "Qt", qt)
    monkeypatch.setitem(sys.modules, "Qt.QtWidgets", widgets)
    path = CHIMERAX_TEMPLATE / "src" / "mvp" / "services" / f"{name}.py"
    spec = importlib.util.spec_from_file_location(f"cx_{name}", path)
    module = importlib.util.module_from_spec(spec)
    monkeypatch.setitem(sys.modules, spec.name, module)
    spec.loader.exec_module(module)
    return module


def test_cmd_service_environment_drops_chimerax_python(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    module = _load_service(monkeypatch, "cmd_service")
    sbl_bin = tmp_path / "sbl" / "bin"
    sbl_bin.mkdir(parents=True)
    monkeypatch.setenv("PYTHONHOME", "/Applications/ChimeraX.app/python")
    monkeypatch.setenv("PYTHONPATH", "/Applications/ChimeraX.app/site-packages")
    monkeypatch.setenv("PATH", "/usr/bin")
    service = module.CmdService(viewer="chimerax", env_overrides={
        "PATH": f"{sbl_bin}:/missing/bin",
        "PYTHONPATH": str(tmp_path),
        "CONDA_PREFIX": str(tmp_path / "sbl"),
    })
    env = service.environment()
    assert "PYTHONHOME" not in env
    assert env["PATH"] == f"{sbl_bin}:/usr/bin"
    assert env["PYTHONPATH"] == str(tmp_path)
    assert env["CONDA_PREFIX"] == str(tmp_path / "sbl")


def test_cmd_service_environment_ignores_missing_captured_paths(monkeypatch: pytest.MonkeyPatch) -> None:
    module = _load_service(monkeypatch, "cmd_service")
    monkeypatch.setenv("PATH", "/usr/bin")
    monkeypatch.delenv("CONDA_PREFIX", raising=False)
    monkeypatch.delenv("PYTHONPATH", raising=False)
    service = module.CmdService(viewer="chimerax", env_overrides={
        "PATH": "/elsewhere/sbl/bin", "PYTHONPATH": "/elsewhere/python", "CONDA_PREFIX": "/elsewhere/sbl"})
    env = service.environment()
    assert env["PATH"] == "/usr/bin"
    assert "PYTHONPATH" not in env and "CONDA_PREFIX" not in env


def test_cmd_service_executables_write_vmd_scripts(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    """The executables write the VMD scripts of the VMD plugin; the post-analysis (--viewer chimerax)
    converts that scene for ChimeraX, so both viewers show the same molecules."""
    module = _load_service(monkeypatch, "cmd_service")
    exe = tmp_path / "fake-sbl.exe"
    exe.write_text("#!/bin/sh\necho '  --volume-viewer arg  Viewer (vmd, pymol, chimerax or none)'\n")
    exe.chmod(0o755)
    service = module.CmdService(viewer="chimerax", env_overrides={})
    assert service.get_auto_flags(str(exe)) == ["--volume-viewer", "vmd"]
    post = tmp_path / "post.py"
    post.write_text("#!/bin/sh\necho 'usage: --viewer {vmd,pymol,chimerax}'\n")
    post.chmod(0o755)
    assert service.post_viewer(str(post)) == "chimerax"


def test_post_viewer_falls_back_to_pymol(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    module = _load_service(monkeypatch, "cmd_service")
    old = tmp_path / "old_post.py"
    old.write_text("#!/bin/sh\necho 'usage: --viewer {vmd,pymol,ngl}'\n")
    new = tmp_path / "new_post.py"
    new.write_text("#!/bin/sh\necho 'usage: --viewer {vmd,pymol,chimerax}'\n")
    for f in (old, new):
        f.chmod(0o755)
    service = module.CmdService(viewer="chimerax", env_overrides={})
    assert service.post_viewer(str(old)) == "pymol"
    assert service.post_viewer(str(new)) == "chimerax"


def test_chimerax_service_selects_chimerax_outputs(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    module = _load_service(monkeypatch, "chimerax_service")
    for name in ("run_volume_chimerax.py", "run_volume.py", "shapes.bild", "view.cxc", "run.vmd", "table.csv"):
        (tmp_path / name).write_text("")
    scripts = [p.name for p in module.ChimeraXService.chimerax_scripts(tmp_path)]
    assert scripts == ["run_volume_chimerax.py", "shapes.bild", "view.cxc"]
    assert module.ChimeraXService.chimerax_scripts(None) == []


class _FakeModel:
    def __init__(self, ident):
        self.id_string = str(ident)
        self.deleted = False


class _FakeModels:
    def __init__(self):
        self._models = []

    def list(self):
        return list(self._models)

    def close(self, models):
        for m in models:
            m.deleted = True
            self._models.remove(m)


def _fake_service(module, opened):
    session = types.SimpleNamespace(models=_FakeModels())
    service = module.ChimeraXService(session)

    def fake_run(command):
        opened.append(command)
        if command.startswith("open"):
            model = _FakeModel(len(session.models._models) + 1)
            session.models._models.append(model)
            return [model]
        return None

    service._run = fake_run
    return service, session


def test_visualize_prefers_post_analysis_scripts(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    module = _load_service(monkeypatch, "chimerax_service")
    out, post = tmp_path / "out", tmp_path / "post"
    post.mkdir(parents=True); out.mkdir()
    (out / "run_boundary_chimerax.py").write_text("")
    (post / "1_chimerax.py").write_text("")
    pdb = tmp_path / "in.pdb"; pdb.write_text("")
    opened: list = []
    service, session = _fake_service(module, opened)
    service.visualize(post_dir=post, output_dir=out, input_file=str(pdb))
    assert [c for c in opened if c.startswith("open")] == [f'open "{post / "1_chimerax.py"}"']

    # Without post-analysis ChimeraX scripts: input structure + executable outputs,
    # and the models of the previous run are closed.
    (post / "1_chimerax.py").unlink()
    opened.clear()
    service.visualize(post_dir=post, output_dir=out, input_file=str(pdb))
    assert [c for c in opened if c.startswith("open")] == [
        f'open "{pdb.resolve()}"', f'open "{out / "run_boundary_chimerax.py"}"']
    assert len(session.models.list()) == 2


# --- background runs ---------------------------------------------------------------

def test_execute_runs_in_input_dir_without_changing_cwd(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    module = _load_service(monkeypatch, "cmd_service")
    run_dir = tmp_path / "inputs"
    run_dir.mkdir()
    exe = tmp_path / "where.sh"
    exe.write_text("#!/bin/sh\npwd > where.txt\n")
    exe.chmod(0o755)
    service = module.CmdService(viewer="chimerax", env_overrides={})
    cwd_before = Path.cwd()
    result = service.execute(str(exe), [], tmp_path / "out", run_cwd=run_dir)
    assert result.returncode == 0
    assert Path.cwd() == cwd_before
    assert Path((run_dir / "where.txt").read_text().strip()).resolve() == run_dir.resolve()
    assert (tmp_path / "out" / "sbl_command.txt").exists()


def test_cancel_stops_the_running_command_and_skips_post(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    import threading
    import time

    module = _load_service(monkeypatch, "cmd_service")
    exe = tmp_path / "slow.sh"
    exe.write_text("#!/bin/sh\nsleep 30 &\nwait\n")  # a child process: the whole group must stop
    exe.chmod(0o755)
    post = tmp_path / "post.sh"
    post.write_text("#!/bin/sh\ntouch post_ran\n")
    post.chmod(0o755)
    service = module.CmdService(viewer="chimerax", env_overrides={})
    plan = {"exe_name": str(exe), "post_script": str(post), "input_file": "", "input_path": "",
            "run_cwd": None, "output_dir": tmp_path / "out", "args": []}
    results = {}
    worker = threading.Thread(target=lambda: results.update(service.run_main(plan)))
    start = time.time()
    worker.start()
    while service._proc is None and time.time() - start < 10:
        time.sleep(0.05)
    service.cancel()
    worker.join(10)
    assert not worker.is_alive()
    assert time.time() - start < 10
    assert results["cancelled"] is True
    assert results["result"].returncode != 0
    assert results["post_dir"] is None


def _qt_app():
    """The (offscreen) Qt application of the tests: widgets need a QApplication, and only one may exist.

    The bin/qt.conf of conda's Qt 5 (next to python) points Qt to the environment's plugins:
    the platform plugins of the PyQt6 wheel are given explicitly.
    """
    PyQt6 = pytest.importorskip("PyQt6")
    os.environ.setdefault("QT_PLUGIN_PATH", str(Path(PyQt6.__file__).parent / "Qt6" / "plugins"))
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from PyQt6 import QtWidgets
    global _QT_APP  # kept alive: Qt aborts on widgets created after the application is collected
    _QT_APP = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    return _QT_APP


_QT_APP = None


def _load_pdf_strategy(monkeypatch: pytest.MonkeyPatch, with_pymupdf: bool):
    """The template's pdf.py on PyQt6 (as ChimeraX's Qt package), with or without PyMuPDF."""
    from PyQt6 import QtCore, QtGui, QtWidgets

    _qt_app()
    qt = types.ModuleType("Qt")
    qt.QtCore, qt.QtGui, qt.QtWidgets = QtCore, QtGui, QtWidgets
    for name, mod in (("Qt", qt), ("Qt.QtCore", QtCore), ("Qt.QtGui", QtGui), ("Qt.QtWidgets", QtWidgets)):
        monkeypatch.setitem(sys.modules, name, mod)
    if with_pymupdf:
        pytest.importorskip("fitz")
    else:
        monkeypatch.setitem(sys.modules, "fitz", None)  # import fitz raises ImportError, as in ChimeraX
    package = types.ModuleType("cx_strategies")
    package.__path__ = [str(CHIMERAX_TEMPLATE / "src" / "mvp" / "services" / "output_strategies")]
    monkeypatch.setitem(sys.modules, "cx_strategies", package)
    for name in ("cx_strategies.pdf", "cx_strategies.base"):
        sys.modules.pop(name, None)
    return importlib.import_module("cx_strategies.pdf")


def _write_pdf(path: Path) -> Path:
    from PyQt6 import QtCore, QtGui

    writer = QtGui.QPdfWriter(str(path))
    writer.setPageSize(QtGui.QPageSize(QtGui.QPageSize.PageSizeId.A6))
    painter = QtGui.QPainter(writer)
    painter.fillRect(QtCore.QRectF(100, 100, 400, 300), QtGui.QColor("darkblue"))  # no text: no fonts offscreen
    painter.end()
    return path


@pytest.fixture
def pdf_host():
    """Factory of output labels (as built by the plugin); they are deleted while pdf.py is still loaded."""
    from PyQt6 import QtWidgets, sip

    hosts = []

    def make(width: int = 400, height: int = 300):
        host = QtWidgets.QLabel()
        host.max_width, host.max_height = width, height
        hosts.append(host)
        return host

    yield make
    for host in hosts:
        sip.delete(host)


def test_pdf_strategy_renders_without_pymupdf(tmp_path: Path, monkeypatch: pytest.MonkeyPatch, pdf_host) -> None:
    """ChimeraX ships no PyMuPDF: PDFs are drawn with Qt's QtPdf instead of leaving the panel empty."""
    from PyQt6 import QtWidgets

    module = _load_pdf_strategy(monkeypatch, with_pymupdf=False)
    pdf, host = _write_pdf(tmp_path / "outputPDF1.pdf"), pdf_host()
    strategy = module.PdfStrategy()
    assert strategy.can_handle(host, pdf, str(tmp_path))
    strategy.render(None, host, pdf, str(tmp_path))
    labels = host.findChildren(QtWidgets.QLabel)
    assert any(not label.pixmap().isNull() for label in labels)
    assert not any(label.text().startswith("[") for label in labels), [label.text() for label in labels]


def test_pdf_strategy_explains_a_missing_pdf_renderer(tmp_path: Path, monkeypatch: pytest.MonkeyPatch, pdf_host) -> None:
    module = _load_pdf_strategy(monkeypatch, with_pymupdf=False)
    monkeypatch.setattr(module, "QPdfDocument", None)
    pdf, host = _write_pdf(tmp_path / "outputPDF1.pdf"), pdf_host()
    strategy = module.PdfStrategy()
    assert strategy.can_handle(host, pdf, str(tmp_path))
    strategy.render(None, host, pdf, str(tmp_path))
    assert "pip install pymupdf" in host.text()


def test_pdf_backends_render_pages_at_the_same_size(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    module = _load_pdf_strategy(monkeypatch, with_pymupdf=True)
    pdf = _write_pdf(tmp_path / "page.pdf")
    sizes = []
    for backend in (module.PyMuPdfDocument(pdf), module.QtPdfDocument(pdf)):
        assert backend.page_count() == 1
        width, height = backend.page_size(0)
        pixmap = backend.render(0, 1.5)
        assert abs(pixmap.width() - round(1.5 * width)) <= 1 and abs(pixmap.height() - round(1.5 * height)) <= 1
        sizes.append((pixmap.width(), pixmap.height()))
    assert abs(sizes[0][0] - sizes[1][0]) <= 1 and abs(sizes[0][1] - sizes[1][1]) <= 1


def test_background_runner_reports_in_gui_thread(monkeypatch: pytest.MonkeyPatch) -> None:
    import threading
    import time

    QtCore = pytest.importorskip("PyQt6.QtCore")
    qt = types.ModuleType("Qt")
    core = types.ModuleType("Qt.QtCore")
    core.QObject = QtCore.QObject
    core.Signal = QtCore.pyqtSignal
    qt.QtCore = core
    monkeypatch.setitem(sys.modules, "Qt", qt)
    monkeypatch.setitem(sys.modules, "Qt.QtCore", core)
    path = CHIMERAX_TEMPLATE / "src" / "mvp" / "services" / "background_runner.py"
    spec = importlib.util.spec_from_file_location("cx_background_runner", path)
    module = importlib.util.module_from_spec(spec)
    monkeypatch.setitem(sys.modules, spec.name, module)
    spec.loader.exec_module(module)

    app = _qt_app()
    runner = module.BackgroundRunner()
    received = []
    runner.finished.connect(lambda tag, result, error: received.append((tag, result, error, threading.current_thread())))

    gate = threading.Event()
    assert runner.start("main", lambda: (gate.wait(5), 42)[1])
    assert runner.busy
    assert not runner.start("again", lambda: 0)  # one job at a time
    gate.set()
    deadline = time.time() + 5
    while not received and time.time() < deadline:
        app.processEvents()
        time.sleep(0.01)
    assert received[0][:3] == ("main", 42, None)
    assert received[0][3] is threading.main_thread()

    def fail():
        raise RuntimeError("boom")

    runner.wait()
    assert runner.start("bad", fail)
    deadline = time.time() + 5
    while len(received) < 2 and time.time() < deadline:
        app.processEvents()
        time.sleep(0.01)
    assert received[1][0] == "bad" and isinstance(received[1][2], RuntimeError)


def test_plan_main_reports_missing_program(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    module = _load_service(monkeypatch, "cmd_service")
    monkeypatch.setenv("PATH", str(tmp_path))
    service = module.CmdService(viewer="chimerax", env_overrides={})
    with pytest.raises(FileNotFoundError, match="not found from ChimeraX"):
        service.plan_main("sbl-not-installed.exe", {}, None)


def test_generator_without_env_capture(tmp_path: Path) -> None:
    gui = ParseGUI.parse_gui(json.loads(VORLUME_SPEC.read_text(encoding="utf-8")))
    gen = GeneratorChimeraX(gui, "sbl-vorlume-pdb.exe", "", template_folder=CHIMERAX_TEMPLATE, env={})
    config = gen.generate_codes()["src/mvp/config.py"]
    assert "default_factory=lambda: {})" in config


# --- install helper -----------------------------------------------------------------

def _load_installer():
    script = PLUGIN_ROOT / "scripts" / "sbl-chimerax-plugin-install.py"
    spec = importlib.util.spec_from_file_location("sbl_chimerax_plugin_install", script)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _make_bundle(tmp_path: Path) -> Path:
    gen = _generator(env={})
    bundle = tmp_path / "bundle"
    for name, code in gen.generate_codes().items():
        (bundle / name).parent.mkdir(parents=True, exist_ok=True)
        (bundle / name).write_text(code, encoding="utf-8")
    return bundle


def test_installer_extracts_archive_and_reads_bundle(tmp_path: Path) -> None:
    import tarfile

    installer = _load_installer()
    bundle = _make_bundle(tmp_path)
    archive = tmp_path / "plugins" / "step3_generated_code" / "chimerax.tar.gz"
    archive.parent.mkdir(parents=True)
    with tarfile.open(archive, "w:gz") as tf:
        for f in bundle.rglob("*"):
            tf.add(f, arcname=f"./{f.relative_to(bundle)}")
    folder = installer.extract(archive, tmp_path / "dest")
    name, tools = installer.bundle_info(folder)
    assert name.startswith("ChimeraX-SBL") and tools
    assert installer.default_extract_dir(archive).name == f"{tmp_path.name}-chimerax"


def test_installer_refuses_unsafe_archives(tmp_path: Path) -> None:
    import io
    import tarfile

    installer = _load_installer()
    archive = tmp_path / "evil.tar.gz"
    with tarfile.open(archive, "w:gz") as tf:
        data = b"x"
        info = tarfile.TarInfo("../escape.txt"); info.size = len(data)
        tf.addfile(info, io.BytesIO(data))
    with pytest.raises(SystemExit):
        installer.extract(archive, tmp_path / "dest")
    assert not (tmp_path / "escape.txt").exists()


def test_installer_dry_run_prints_devel_install(tmp_path: Path, capsys: pytest.CaptureFixture) -> None:
    installer = _load_installer()
    bundle = _make_bundle(tmp_path)
    fake = tmp_path / "ChimeraX"
    fake.write_text("#!/bin/sh\nexit 0\n"); fake.chmod(0o755)
    assert installer.main([str(bundle), "--chimerax", str(fake), "--dry-run"]) == 0
    out = capsys.readouterr().out
    assert f'devel install "{bundle.resolve()}" user true' in out
    assert installer.main(["--uninstall", str(bundle), "--chimerax", str(fake), "--dry-run"]) == 0
    assert "toolshed uninstall ChimeraX-SBL" in capsys.readouterr().out


def test_cli_generates_chimerax_bundle_from_spec(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    script = PLUGIN_ROOT / "scripts" / "sbl-autoclip.py"
    spec = importlib.util.spec_from_file_location("sbl_autoclip_cli_spec", script)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    monkeypatch.setenv("SBL_DIR", str(PLUGIN_ROOT.parents[1]))
    out = tmp_path / "chimerax"
    cli = module.AutoCLIPCLI(["--spec", str(VORLUME_SPEC), "--exe", "sbl-vorlume-pdb.exe", "--title", "Vorlume",
                              "--post-script", "vorlume_pdb_plugin_post_analysis.py", "--format", "chimerax",
                              "--no-env-capture", "--gui-output", str(out)])
    assert cli.execute() == 0
    assert (out / "pyproject.toml").is_file() and (out / "src" / "tool.py").is_file()
    config = (out / "src" / "mvp" / "config.py").read_text()
    assert "default_factory=lambda: {})" in config
    assert "exe_name: str = 'sbl-vorlume-pdb.exe'" in config


def test_cli_requires_ui_and_flags_without_spec() -> None:
    script = PLUGIN_ROOT / "scripts" / "sbl-autoclip.py"
    spec = importlib.util.spec_from_file_location("sbl_autoclip_cli_req", script)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    with pytest.raises(SystemExit):
        module.AutoCLIPCLI(["--exe", "x", "--format", "chimerax"]).parse_args()


# --- PyMOL template shares the cancellable command service -----------------------

PYMOL_TEMPLATE = PLUGIN_ROOT / "template_files" / "pymol"


def _load_pymol_service(monkeypatch: pytest.MonkeyPatch, name: str):
    qt = types.ModuleType("pymol.Qt")
    widgets = types.ModuleType("pymol.Qt.QtWidgets")
    for cls in ("QLineEdit", "QCheckBox", "QComboBox", "QAbstractSpinBox"):
        setattr(widgets, cls, type(cls, (), {}))
    qt.QtWidgets = widgets
    pymol = types.ModuleType("pymol")
    pymol.Qt = qt
    monkeypatch.setitem(sys.modules, "pymol", pymol)
    monkeypatch.setitem(sys.modules, "pymol.Qt", qt)
    path = PYMOL_TEMPLATE / "mvp" / "services" / f"{name}.py"
    spec = importlib.util.spec_from_file_location(f"pm_{name}", path)
    module = importlib.util.module_from_spec(spec)
    monkeypatch.setitem(sys.modules, spec.name, module)
    spec.loader.exec_module(module)
    return module


def test_pymol_cmd_service_keeps_environment_and_viewer(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    module = _load_pymol_service(monkeypatch, "cmd_service")
    monkeypatch.setenv("PYTHONPATH", "/sbl/python")
    service = module.CmdService()
    assert service.viewer == "pymol" and service.APP_NAME == "PyMOL"
    assert service.environment()["PYTHONPATH"] == "/sbl/python"
    assert service.post_viewer("anything.py") == "pymol"
    exe = tmp_path / "fake.exe"
    exe.write_text("#!/bin/sh\necho '  --surface-viewer arg  Viewer (vmd, pymol, chimerax or none)'\n")
    exe.chmod(0o755)
    assert service.get_auto_flags(str(exe)) == ["--surface-viewer", "pymol"]
    monkeypatch.setenv("PATH", str(tmp_path))
    with pytest.raises(FileNotFoundError, match="not found from PyMOL"):
        service.plan_main("sbl-missing.exe", {}, None)


def test_pymol_template_uses_background_runner() -> None:
    gui = (PYMOL_TEMPLATE / "gui.py").read_text(encoding="utf-8")
    assert "BackgroundRunner" in gui and "plan_main" in gui and "cancel_run" in gui
    runner = (PYMOL_TEMPLATE / "mvp" / "services" / "background_runner.py").read_text(encoding="utf-8")
    assert "from pymol.Qt import QtCore" in runner
    for path in PYMOL_TEMPLATE.rglob("*.py"):
        ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
        assert "from Qt import" not in path.read_text(encoding="utf-8"), path


def test_installer_capture_env_records_environment(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    installer = _load_installer()
    bundle = _make_bundle(tmp_path)
    captured = installer.capture_environment(bundle, env={"PATH": "/sbl/bin", "SBL_DIR": "/sbl", "HOME": "/h"},
                                             python_dirs=[])
    assert captured == {"PATH": "/sbl/bin", "SBL_DIR": "/sbl"}
    config = (bundle / "src" / "mvp" / "config.py").read_text()
    assert "default_factory=lambda: {'PATH': '/sbl/bin', 'SBL_DIR': '/sbl'})" in config
    # idempotent: a second capture replaces the first
    installer.capture_environment(bundle, env={"PATH": "/other/bin"}, python_dirs=[])
    assert "{'PATH': '/other/bin'}" in (bundle / "src" / "mvp" / "config.py").read_text()


def test_installer_capture_env_records_sbl_python_modules(tmp_path: Path) -> None:
    """The post-analysis scripts import flat SBL modules (site-packages/SBL): the plugin must find
    them although the shell running the installation has no PYTHONPATH (pixi run, cmake --install)."""
    installer = _load_installer()
    bundle = _make_bundle(tmp_path)
    sbl_dirs = ["/env/site-packages/SBL", "/env/site-packages"]
    captured = installer.capture_environment(bundle, env={"PATH": "/env/bin"}, python_dirs=sbl_dirs)
    assert captured["PYTHONPATH"] == os.pathsep.join(sbl_dirs)
    # an existing PYTHONPATH is kept, after the SBL folders and without duplicates
    captured = installer.capture_environment(
        bundle, env={"PYTHONPATH": os.pathsep.join(["/env/site-packages", "/mine"])}, python_dirs=sbl_dirs)
    assert captured["PYTHONPATH"] == os.pathsep.join(sbl_dirs + ["/mine"])
    # by default, the folders of the Python running the installer
    default = installer.sbl_python_dirs()
    purelib = sysconfig.get_paths()["purelib"]
    assert default == [os.path.join(purelib, "SBL"), purelib]


# --- Open viewer structure selection & staging export ----------------------------

def test_chimerax_widget_builder_adds_viewer_button_only_for_input_structures() -> None:
    spectral_spec = (
        PLUGIN_ROOT.parent / "Spectral_domain_explorer" / "plugins" / "step2_formal_spec" / "Spectral domain finder_gui.json"
    )
    gui = ParseGUI.parse_gui(json.loads(spectral_spec.read_text(encoding="utf-8")))
    gen = GeneratorChimeraX(gui, "sbl-spectraldom.exe", "", template_folder=CHIMERAX_TEMPLATE, env={})
    wb = gen.generate_codes()["src/mvp/ui/widget_builders.py"]
    assert "self.entry_types['pdb_fpath_0'] = 'isInputStructure'" in wb
    assert "v='pdb_fpath_0': on_select_viewer_model(v)" in wb
    # Auxiliary non-structure file fields must NOT get the viewer-model button
    assert "v='msa_fpath_0': on_select_viewer_model(v)" not in wb
    assert "v='structures_fpath_0': on_select_viewer_model(v)" not in wb


def test_chimerax_service_lists_only_live_atomic_structures(monkeypatch: pytest.MonkeyPatch) -> None:
    module = _load_service(monkeypatch, "chimerax_service")
    m_af = types.SimpleNamespace(
        id_string="1", name="AlphaFold P29474",
        filename="/Users/u/Downloads/ChimeraX/AlphaFold/AF-P29474-F1-model_v6.cif",
        deleted=False, atoms=[1, 2],
    )
    m_mem = types.SimpleNamespace(id_string="2", name="split chain A", filename=None, deleted=False, atoms=[1])
    m_deleted = types.SimpleNamespace(id_string="3", name="old", filename="old.pdb", deleted=True, atoms=[1])
    m_bild = types.SimpleNamespace(id_string="4", name="shapes.bild", filename="shapes.bild", deleted=False)

    session = types.SimpleNamespace(models=types.SimpleNamespace(list=lambda **_kw: [m_af, m_mem, m_deleted, m_bild]))
    service = module.ChimeraXService(session)
    found = service.list_open_structures()
    assert [s["id"] for s in found] == ["1", "2"]
    assert found[0]["label"] == "#1: AlphaFold P29474 (AF-P29474-F1-model_v6.cif)"
    assert found[1]["label"] == "#2: split chain A"


def test_chimerax_service_exports_fetched_cif_as_pdb_and_falls_back_to_mmcif(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    import re as _re

    module = _load_service(monkeypatch, "chimerax_service")
    m_af = types.SimpleNamespace(
        id_string="1", name="AlphaFold P29474",
        filename="/cache/ChimeraX/AlphaFold/AF-P29474-F1-model_v6.cif",
        deleted=False, atoms=[1], num_atoms=1200, residues=types.SimpleNamespace(chain_ids=["A"] * 150),
    )
    # 2-character chain IDs: ChimeraX saves them in PDB columns 21-22 without any error
    m_big = types.SimpleNamespace(
        id_string="2.1", name="huge complex",
        filename="/cache/ChimeraX/PDB/8big.bcif",
        deleted=False, atoms=[1], num_atoms=5000, residues=types.SimpleNamespace(chain_ids=["AA", "AB", "B"]),
    )
    m_many_atoms = types.SimpleNamespace(
        id_string="3", name="ribosome", filename="/cache/4v6x.cif",
        deleted=False, atoms=[1], num_atoms=250000, residues=types.SimpleNamespace(chain_ids=["A"]),
    )
    m_fails = types.SimpleNamespace(id_string="4", name="odd", filename="", deleted=False, atoms=[1])
    session = types.SimpleNamespace(
        models=types.SimpleNamespace(list=lambda **_kw: [m_af, m_big, m_many_atoms, m_fails]))
    service = module.ChimeraXService(session)
    commands: list[str] = []

    def fake_run(cmd: str):
        commands.append(cmd)
        match = _re.match(r'^save "([^"]+)" models #(\S+) format (\S+)$', cmd)
        assert match, f"unexpected save command: {cmd}"
        out_path, mid, fmt = Path(match.group(1)), match.group(2), match.group(3)
        if mid == "4" and fmt == "pdb":
            raise RuntimeError("cannot save PDB")
        out_path.write_text("ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00 95.00\n", encoding="utf-8")

    service._run = fake_run

    # Fetched AlphaFold .cif -> exported cleanly to isolated staging .pdb
    exported_af = service.export_structure("1", staging_dir=tmp_path)
    assert exported_af == tmp_path / "m_1" / "AF-P29474-F1-model_v6.pdb"
    assert exported_af.is_file()
    assert commands[-1].endswith("models #1 format pdb")

    # Chain IDs or atom counts that PDB cannot hold -> mmCIF directly, PDB never attempted
    commands.clear()
    exported_big = service.export_structure("2.1", staging_dir=tmp_path)
    assert exported_big == tmp_path / "m_2_1" / "8big.cif"
    assert exported_big.is_file()
    exported_many = service.export_structure("3", staging_dir=tmp_path)
    assert exported_many == tmp_path / "m_3" / "4v6x.cif"
    assert [c.rsplit(" ", 1)[-1] for c in commands] == ["mmcif", "mmcif"]

    # A failing PDB export falls back to mmCIF without leaving a partial PDB
    exported_odd = service.export_structure("4", staging_dir=tmp_path)
    assert exported_odd == tmp_path / "m_4" / "odd.cif"
    assert not (tmp_path / "m_4" / "odd.pdb").exists()


def test_chimerax_service_refreshes_exports_of_open_models_only(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    module = _load_service(monkeypatch, "chimerax_service")
    model = types.SimpleNamespace(id_string="1", name="1ubq", filename="", deleted=False, atoms=[1])
    session = types.SimpleNamespace(models=types.SimpleNamespace(list=lambda **_kw: [model]))
    service = module.ChimeraXService(session)
    saves: list[str] = []

    def fake_run(cmd: str):
        saves.append(cmd)
        Path(cmd.split('"')[1]).write_text(f"ATOM {len(saves)}\n", encoding="utf-8")

    service._run = fake_run
    staged = service.export_structure("1", staging_dir=tmp_path / "stage")
    assert staged.read_text(encoding="utf-8") == "ATOM 1\n"

    # The run re-exports the model: the staged file shows its current state
    assert service.refresh_export(str(staged)) == staged
    assert staged.read_text(encoding="utf-8") == "ATOM 2\n"
    # A file the user picked is not a staged export
    assert service.refresh_export(str(tmp_path / "mine.pdb")) is None
    # Once the model is closed, the last export is kept as is
    model.deleted = True
    assert service.refresh_export(str(staged)) is None
    assert len(saves) == 2


def test_chimerax_visualize_keeps_user_fetched_model_open(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    module = _load_service(monkeypatch, "chimerax_service")
    opened: list[str] = []
    service, session = _fake_service(module, opened)
    user_model = _FakeModel("1")
    session.models._models.append(user_model)

    post = tmp_path / "post"
    post.mkdir()
    (post / "1_chimerax.py").write_text("")
    service.visualize(post_dir=post)
    service.visualize(post_dir=post)

    assert not user_model.deleted
    assert user_model in session.models.list()
    assert len(session.models.list()) == 2  # user's model + latest visualization only


def test_chimerax_visualize_does_not_reopen_structure_taken_from_open_model(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    module = _load_service(monkeypatch, "chimerax_service")
    opened: list[str] = []
    service, session = _fake_service(module, opened)
    run_open = service._run

    def run(command: str):
        if command.startswith("save"):
            Path(command.split('"')[1]).write_text("ATOM\n", encoding="utf-8")
            return None
        return run_open(command)

    service._run = run
    user_model = _FakeModel("1")
    session.models._models.append(user_model)
    staged = service.export_structure(
        {"id": "1", "name": "1ubq", "filename": "", "model": user_model}, staging_dir=tmp_path / "stage")
    out = tmp_path / "out"
    out.mkdir()

    # Without post-analysis scripts the input is opened, but this one is already open as #1
    service.visualize(post_dir=None, output_dir=out, input_file=str(staged))
    assert [c for c in opened if c.startswith("open")] == []

    # Once its model is closed, the staged copy is the only one left: it is opened
    session.models.close([user_model])
    service.visualize(post_dir=None, output_dir=out, input_file=str(staged))
    assert [c for c in opened if c.startswith("open")] == [f'open "{staged.resolve()}"']


def test_chimerax_plugin_widget_autofill_and_model_picker(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    from PyQt6 import QtCore, QtGui, QtWidgets

    _qt_app()
    qt = types.ModuleType("Qt")
    qt.QtCore, qt.QtGui, qt.QtWidgets = QtCore, QtGui, QtWidgets
    core_compat = types.SimpleNamespace(
        **{k: getattr(QtCore, k) for k in dir(QtCore) if not k.startswith("__")},
        Signal=QtCore.pyqtSignal,
    )
    qt.QtCore = core_compat
    for name, mod in (("Qt", qt), ("Qt.QtCore", core_compat), ("Qt.QtGui", QtGui), ("Qt.QtWidgets", QtWidgets)):
        monkeypatch.setitem(sys.modules, name, mod)

    # Generate a real ChimeraX plugin from Vorlume (1 isInputStructure) into tmp_path
    bundle = tmp_path / "cx_bundle"
    for item in CHIMERAX_TEMPLATE.rglob("*"):
        rel = item.relative_to(CHIMERAX_TEMPLATE)
        target = bundle / rel
        if item.is_dir():
            target.mkdir(parents=True, exist_ok=True)
        else:
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(item.read_bytes())
    for rel, code in _generator(env={}).generate_codes().items():
        (bundle / rel).write_text(code, encoding="utf-8")

    pkg_name = "cx_widget_test_pkg"
    for key in [k for k in sys.modules if k == pkg_name or k.startswith(pkg_name + ".")]:
        monkeypatch.delitem(sys.modules, key)
    pkg = types.ModuleType(pkg_name)
    pkg.__path__ = [str(bundle / "src")]
    monkeypatch.setitem(sys.modules, pkg_name, pkg)
    gui_mod = importlib.import_module(f"{pkg_name}.gui")

    m1 = types.SimpleNamespace(id_string="1", name="AlphaFold P29474", filename="/cache/AF-P29474.cif", deleted=False, atoms=[1])
    m2 = types.SimpleNamespace(id_string="2", name="1ubq", filename="/cache/1ubq.cif", deleted=False, atoms=[1])
    models = [m1]
    session = types.SimpleNamespace(
        models=types.SimpleNamespace(list=lambda **_kw: list(models)),
        logger=types.SimpleNamespace(status=lambda *_a, **_kw: None),
    )

    def _fake_export(self, structure, staging_dir=None):
        sid = structure["id"] if isinstance(structure, dict) else str(structure)
        out = tmp_path / f"exported_{sid}.pdb"
        out.write_text("ATOM\n", encoding="utf-8")
        return out

    monkeypatch.setattr(gui_mod.ChimeraXService, "export_structure", _fake_export)

    # 1. Exactly 1 open structure + 1 isInputStructure field -> auto-filled on open
    w1 = gui_mod.PluginWidget(session)
    assert w1.builder.vars["filename_0"].text() == str(tmp_path / "exported_1.pdb")
    w1.close()

    # 2. 2 open structures -> NOT auto-filled on open; clicking picker lets user choose #2
    models.append(m2)
    w2 = gui_mod.PluginWidget(session)
    assert w2.builder.vars["filename_0"].text() == ""
    monkeypatch.setattr(
        gui_mod.QInputDialog, "getItem",
        staticmethod(lambda _p, _t, _l, items, *_a: (items[1], True)),
    )
    w2.select_viewer_model("filename_0")
    assert w2.builder.vars["filename_0"].text() == str(tmp_path / "exported_2.pdb")

    # Run re-exports the picked model first, so that the executable reads its current state
    refreshed = tmp_path / "refreshed_2.cif"
    monkeypatch.setattr(
        gui_mod.ChimeraXService, "refresh_export",
        lambda self, path: refreshed if path == str(tmp_path / "exported_2.pdb") else None,
    )
    assert w2._refresh_viewer_exports()
    assert w2.builder.vars["filename_0"].text() == str(refreshed)

    # A model that is still open but cannot be exported stops the run with a warning
    warnings: list[str] = []
    monkeypatch.setattr(w2.notify_service, "show_warning", lambda title, msg, parent=None: warnings.append(title))

    def _refresh_fails(self, path):
        raise RuntimeError("save failed")

    monkeypatch.setattr(gui_mod.ChimeraXService, "refresh_export", _refresh_fails)
    assert not w2._refresh_viewer_exports()
    assert warnings == ["From ChimeraX"]
    w2.close()

    # 3. 0 open structures -> info dialog shown, entry unchanged
    models.clear()
    info_calls = []
    monkeypatch.setattr(w2.notify_service, "show_info", lambda title, msg, parent=None: info_calls.append((title, msg)))
    w2.select_viewer_model("filename_0")
    assert len(info_calls) == 1 and "No atomic structure" in info_calls[0][1]

    # 4. Multi-structure plugin (Kpax: 2 isInputStructure fields) -> must NOT auto-fill even with 1 open model
    kpax_spec = PLUGIN_ROOT.parent / "Kpax" / "plugins" / "step2_formal_spec" / "Kpax aligner_gui.json"
    kpax_gui = ParseGUI.parse_gui(json.loads(kpax_spec.read_text(encoding="utf-8")))
    kpax_gen = GeneratorChimeraX(kpax_gui, "sbl-kpax-iterative-alignment.exe", "", template_folder=CHIMERAX_TEMPLATE, env={})
    kpax_bundle = tmp_path / "kpax_bundle"
    for item in CHIMERAX_TEMPLATE.rglob("*"):
        rel = item.relative_to(CHIMERAX_TEMPLATE)
        target = kpax_bundle / rel
        if item.is_dir():
            target.mkdir(parents=True, exist_ok=True)
        else:
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(item.read_bytes())
    for rel, code in kpax_gen.generate_codes().items():
        (kpax_bundle / rel).write_text(code, encoding="utf-8")

    kpax_pkg_name = "cx_kpax_widget_test_pkg"
    for key in [k for k in sys.modules if k == kpax_pkg_name or k.startswith(kpax_pkg_name + ".")]:
        monkeypatch.delitem(sys.modules, key)
    kpax_pkg = types.ModuleType(kpax_pkg_name)
    kpax_pkg.__path__ = [str(kpax_bundle / "src")]
    monkeypatch.setitem(sys.modules, kpax_pkg_name, kpax_pkg)
    kpax_gui_mod = importlib.import_module(f"{kpax_pkg_name}.gui")
    monkeypatch.setattr(kpax_gui_mod.ChimeraXService, "export_structure", _fake_export)

    models.append(m1)
    w_kpax = kpax_gui_mod.PluginWidget(session)
    assert w_kpax.builder.vars["filename_0"].text() == ""
    assert w_kpax.builder.vars["filename_1"].text() == ""
    w_kpax.close()


def test_pymol_service_lists_exports_and_preserves_user_objects(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    qt = types.ModuleType("pymol.Qt")
    widgets = types.ModuleType("pymol.Qt.QtWidgets")
    for cls in ("QMessageBox", "QDialog", "QVBoxLayout", "QTextEdit"):
        setattr(widgets, cls, type(cls, (), {}))
    qt.QtWidgets = widgets

    objects = {"1ubq": "object:molecule", "cgo_spheres": "object:cgo"}
    chains = {"big_mol": ["AA", "AB"]}  # PyMOL writes such chain IDs as "A" in PDB, without error
    saved: list[tuple[str, str]] = []
    deleted: list[str] = []

    class FakeCmd:
        @staticmethod
        def get_object_list(_sel="(all)"):
            return list(objects.keys())

        @staticmethod
        def get_names(_mode="objects"):
            return list(objects.keys())

        @staticmethod
        def get_type(name):
            return objects[name]

        @staticmethod
        def get_chains(name):
            return chains.get(name, ["A"])

        @staticmethod
        def count_atoms(_name):
            return 600

        @staticmethod
        def save(path, selection):
            saved.append((path, selection))
            if selection == "odd_mol" and path.endswith(".pdb"):
                raise RuntimeError("cannot save PDB")
            Path(path).write_text(f"ATOM {len(saved)}\n", encoding="utf-8")

        @staticmethod
        def delete(name):
            deleted.append(name)
            objects.pop(name, None)

        @staticmethod
        def run(py_file):
            # Simulate a post-analysis script adding plugin objects
            objects["plddt_structure"] = "object:molecule"
            objects["abstraqt_structure"] = "object:molecule"

        @staticmethod
        def refresh():
            pass

    pymol = types.ModuleType("pymol")
    pymol.Qt = qt
    pymol.cmd = FakeCmd
    monkeypatch.setitem(sys.modules, "pymol", pymol)
    monkeypatch.setitem(sys.modules, "pymol.Qt", qt)
    monkeypatch.setitem(sys.modules, "pymol.cmd", FakeCmd)

    path = PYMOL_TEMPLATE / "mvp" / "services" / "pymol_service.py"
    spec = importlib.util.spec_from_file_location("pm_pymol_service_test", path)
    module = importlib.util.module_from_spec(spec)
    monkeypatch.setitem(sys.modules, spec.name, module)
    spec.loader.exec_module(module)

    service = module.PyMolService()
    # Lists only molecular structures (filters out CGO)
    listed = service.list_open_structures()
    assert [s["id"] for s in listed] == ["1ubq"]

    # Export PDB normally; the file stem differs from the object name, so that a script loading
    # the staged file creates a new object instead of adding a state to the user's "1ubq"
    pdb_out = service.export_structure("1ubq", staging_dir=tmp_path)
    assert pdb_out == tmp_path / "m_1ubq" / "1ubq_input.pdb" and pdb_out.is_file()
    objects["2abc"] = objects["2abc_input"] = "object:molecule"
    assert service.export_structure("2abc", staging_dir=tmp_path).name == "2abc_input2.pdb"

    # Chain IDs that PDB cannot hold -> mmCIF directly, PDB never attempted
    objects["big_mol"] = "object:molecule"
    saved.clear()
    cif_out = service.export_structure("big_mol", staging_dir=tmp_path)
    assert cif_out == tmp_path / "m_big_mol" / "big_mol_input.cif" and cif_out.is_file()
    assert saved == [(str(cif_out), "big_mol")]

    # Fallback to mmCIF when PDB save fails
    objects["odd_mol"] = "object:molecule"
    odd_out = service.export_structure("odd_mol", staging_dir=tmp_path)
    assert odd_out == tmp_path / "m_odd_mol" / "odd_mol_input.cif"
    assert not (tmp_path / "m_odd_mol" / "odd_mol_input.pdb").exists()

    # Run re-exports a loaded object; a deleted object keeps its last export
    before = pdb_out.read_text(encoding="utf-8")
    assert service.refresh_export(str(pdb_out)) == pdb_out
    assert pdb_out.read_text(encoding="utf-8") != before
    assert service.refresh_export(str(tmp_path / "mine.pdb")) is None
    objects.pop("odd_mol")
    assert service.refresh_export(str(odd_out)) is None

    # visualize() must preserve user's pre-existing objects and only delete plugin objects on rerun
    post_dir = tmp_path / "post"
    post_dir.mkdir()
    (post_dir / "1.py").write_text("# mock pymol script\n", encoding="utf-8")
    service.visualize(post_dir)
    assert "all" not in deleted
    assert "1ubq" in objects and "plddt_structure" in objects

    deleted.clear()
    service.visualize(post_dir)
    assert set(deleted) == {"plddt_structure", "abstraqt_structure"}
    assert "1ubq" in objects and "big_mol" in objects and "cgo_spheres" in objects

    # The objects of the plugin are replaced at the next run: they do not change the staged name
    objects["1ubq_input"] = "object:molecule"
    service._plugin_objects.add("1ubq_input")
    assert service.export_structure("1ubq", staging_dir=tmp_path) == pdb_out


# --- Structure ID resolution: open-model matching + auto-fetch -------------------

def test_parse_structure_id_recognizes_ids_and_rejects_local_paths(monkeypatch: pytest.MonkeyPatch) -> None:
    cx = _load_service(monkeypatch, "chimerax_service")
    parse = cx.parse_structure_id

    assert parse("1vfb") == ("pdb", "1vfb")
    assert parse("1vfb.pdb") == ("pdb", "1vfb")
    assert parse("1VFB.cif") == ("pdb", "1VFB")
    assert parse("pdb:1vfb.pdb") == ("pdb", "1vfb")
    assert parse("pdb_00001vfb") == ("pdb", "00001vfb")
    assert parse("P29474") == ("alphafold", "P29474")
    assert parse("P29474.pdb") == ("alphafold", "P29474")
    assert parse("afdb:P29474") == ("alphafold", "P29474")
    assert parse("alphafold:AF-Q8N9C0-2-F1-model_v6.cif") == ("alphafold", "AF-Q8N9C0-2-F1-v6")
    assert parse("AF-P29474-F1") == ("alphafold", "P29474")
    assert parse("AF-P29474-F1-model_v4.pdb") == ("alphafold", "AF-P29474-F1-v4")
    assert parse("pubchem:2244") == ("pubchem", "2244")

    # Local paths, non-ID filenames, multi-file strings, and URLs must NOT be fetched
    for non_id in (
        "", "/tmp/1vfb.pdb", "./1vfb.pdb", "~/1vfb.pdb", "data/1vfb.pdb",
        "my_missing_protein.pdb", "complex.cif", "#1", "1vfb 1ubq",
        "https://example.com/1vfb.pdb", "C:\\1vfb.pdb",
    ):
        assert parse(non_id) is None, non_id


def test_chimerax_resolve_matches_open_model_before_fetching_and_fetches_id(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    import re as _re

    module = _load_service(monkeypatch, "chimerax_service")
    m_open = types.SimpleNamespace(
        id_string="1", name="1vfb.cif",
        filename="/cache/ChimeraX/PDB/1vfb.cif",
        deleted=False, atoms=[1], num_atoms=100,
        residues=types.SimpleNamespace(chain_ids=["A"]),
    )
    m_af = types.SimpleNamespace(
        id_string="2", name="AlphaFold P29474",
        filename="/cache/ChimeraX/AlphaFold/AF-P29474-F1-model_v6.cif",
        deleted=False, atoms=[1], num_atoms=100,
        residues=types.SimpleNamespace(chain_ids=["A"]),
    )
    models = [m_open, m_af]
    session = types.SimpleNamespace(models=types.SimpleNamespace(list=lambda **_kw: list(models)))
    service = module.ChimeraXService(session)
    commands: list[str] = []

    def fake_run(cmd: str):
        commands.append(cmd)
        if cmd.startswith("open "):
            spec = cmd[len("open "):].strip()
            db, ident = spec.split(":", 1)
            new_id = str(len(models) + 1)
            new_model = types.SimpleNamespace(
                id_string=new_id,
                name=f"AlphaFold {ident}" if db == "alphafold" else f"{ident}.cif",
                filename=f"/cache/{ident}.cif",
                deleted=False, display=True, atoms=[1], num_atoms=80,
                residues=types.SimpleNamespace(chain_ids=["A"]),
            )
            models.append(new_model)
            return [new_model]
        hm = _re.match(r'^hide #(\S+) models$', cmd)
        if hm:
            for mod in models:
                if mod.id_string == hm.group(1):
                    mod.display = False
            return None
        m = _re.match(r'^save "([^"]+)" models #(\S+) format (\S+)$', cmd)
        assert m, f"unexpected command: {cmd}"
        Path(m.group(1)).write_text("ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00 90.00\n", encoding="utf-8")

    service._run = fake_run

    # 1. Existing local file -> untouched (returns None, no ChimeraX commands run)
    local_file = tmp_path / "local.pdb"
    local_file.write_text("ATOM\n", encoding="utf-8")
    assert service.resolve_structure_input(str(local_file), staging_dir=tmp_path) is None
    assert commands == []

    # 2. Match open model by ID ('1vfb', '1vfb.pdb', '#1') and AlphaFold ID ('P29474', 'afdb:P29474') without fetching
    for query in ("1vfb", "1vfb.pdb", "#1"):
        out = service.resolve_structure_input(query, staging_dir=tmp_path / "s1")
        assert out == tmp_path / "s1" / "m_1" / "1vfb.pdb"
    for query in ("P29474", "afdb:P29474", "AF-P29474-F1-model_v6.pdb"):
        out = service.resolve_structure_input(query, staging_dir=tmp_path / "s2")
        assert out == tmp_path / "s2" / "m_2" / "AF-P29474-F1-model_v6.pdb"
    assert not any(c.startswith("open ") for c in commands)
    assert not any(c.startswith("hide ") for c in commands)

    # 3. Unopened PDB ID ('1ubq' or '1ubq.pdb') -> auto-fetches via ChimeraX 'open pdb:1ubq', exports .pdb, and hides it
    out_ubq = service.resolve_structure_input("1ubq.pdb", staging_dir=tmp_path / "s3")
    assert out_ubq == tmp_path / "s3" / "m_3" / "1ubq.pdb" and out_ubq.is_file()
    assert "open pdb:1ubq" in commands
    assert "hide #3 models" in commands
    assert models[2].display is False

    # 4. Unopened AlphaFold ID ('afdb:Q8N9C0') -> maps afdb -> alphafold, fetches, and hides it
    out_af = service.resolve_structure_input("afdb:Q8N9C0", staging_dir=tmp_path / "s4")
    assert out_af == tmp_path / "s4" / "m_4" / "Q8N9C0.pdb" and out_af.is_file()
    assert "open alphafold:Q8N9C0" in commands
    assert "hide #4 models" in commands
    assert models[3].display is False

    # 5. Nonexistent non-ID filename -> returns None without fetching
    before_len = len(commands)
    assert service.resolve_structure_input("not_a_real_file.pdb", staging_dir=tmp_path / "s5") is None
    assert len(commands) == before_len

    # 6. A relative path found in the folder the executable runs in is a file: left as is,
    #    although it looks like an ID and matches the stem of an open model
    run_dir = tmp_path / "data"
    run_dir.mkdir()
    for name in ("1xyz.pdb", "1vfb.pdb"):
        (run_dir / name).write_text("ATOM\n", encoding="utf-8")
    for query in ("1xyz.pdb", "1vfb.pdb"):
        assert service.resolve_structure_input(query, base_dir=run_dir, staging_dir=tmp_path / "s6") is None
    assert len(commands) == before_len

    # 7. Substitutions are confirmed first; declining exports and fetches nothing
    asked: list[tuple[str, str]] = []

    def decline(value, replacement):
        asked.append((value, replacement))
        return False

    for query in ("2abc.pdb", "1vfb"):
        with pytest.raises(module.StructureInputDeclined):
            service.resolve_structure_input(query, staging_dir=tmp_path / "s7", confirm=decline)
    assert asked == [("2abc.pdb", "pdb:2abc, fetched by ChimeraX"), ("1vfb", "the open model #1: 1vfb.cif")]
    assert len(commands) == before_len
    assert service.resolve_structure_input("1vfb", staging_dir=tmp_path / "s7", confirm=lambda *_a: True) == (
        tmp_path / "s7" / "m_1" / "1vfb.pdb")


def test_pymol_resolve_matches_loaded_object_and_fetches_pdb_and_alphafold(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    qt = types.ModuleType("pymol.Qt")
    widgets = types.ModuleType("pymol.Qt.QtWidgets")
    for cls in ("QMessageBox", "QDialog", "QVBoxLayout", "QTextEdit"):
        setattr(widgets, cls, type(cls, (), {}))
    qt.QtWidgets = widgets

    objects = {"1vfb": "object:molecule"}
    fetched: list[str] = []
    loaded: list[tuple[str, str]] = []
    disabled: list[str] = []

    class FakeCmd:
        @staticmethod
        def get_object_list(_sel="(all)"):
            return list(objects.keys())

        @staticmethod
        def get_names(_mode="objects"):
            return list(objects.keys())

        @staticmethod
        def get_type(name):
            return objects[name]

        @staticmethod
        def get_chains(_name):
            return ["A"]

        @staticmethod
        def count_atoms(_name):
            return 200

        @staticmethod
        def fetch(code, async_=0, path=None):
            fetched.append(code)
            objects[code] = "object:molecule"

        @staticmethod
        def load(fpath, obj_name=None):
            loaded.append((fpath, obj_name or Path(fpath).stem))
            objects[obj_name or Path(fpath).stem] = "object:molecule"

        @staticmethod
        def save(fpath, selection):
            Path(fpath).write_text(f"ATOM {selection}\n", encoding="utf-8")

        @staticmethod
        def disable(name):
            disabled.append(name)

        @staticmethod
        def refresh():
            pass

    pymol = types.ModuleType("pymol")
    pymol.Qt = qt
    pymol.cmd = FakeCmd
    monkeypatch.setitem(sys.modules, "pymol", pymol)
    monkeypatch.setitem(sys.modules, "pymol.Qt", qt)
    monkeypatch.setitem(sys.modules, "pymol.cmd", FakeCmd)

    path = PYMOL_TEMPLATE / "mvp" / "services" / "pymol_service.py"
    spec = importlib.util.spec_from_file_location("pm_resolve_test", path)
    module = importlib.util.module_from_spec(spec)
    monkeypatch.setitem(sys.modules, spec.name, module)
    spec.loader.exec_module(module)

    service = module.PyMolService()

    # Open object matched by '1vfb' and '1vfb.pdb' without calling fetch or hiding it
    out_open = service.resolve_structure_input("1vfb.pdb", staging_dir=tmp_path / "s1")
    assert out_open == tmp_path / "s1" / "m_1vfb" / "1vfb_input.pdb"
    assert fetched == []
    assert disabled == []

    # Unloaded PDB ID fetched synchronously via cmd.fetch and hidden via cmd.disable
    out_new = service.resolve_structure_input("1ubq", staging_dir=tmp_path / "s2")
    assert out_new == tmp_path / "s2" / "m_1ubq" / "1ubq_input.pdb"
    assert fetched == ["1ubq"]
    assert disabled == ["1ubq"]

    # AlphaFold ID downloaded, loaded into PyMOL, exported, and hidden
    def _fake_af_dl(ident, dest_dir):
        dest_dir.mkdir(parents=True, exist_ok=True)
        f = dest_dir / "AF-P29474-F1-model_v6.cif"
        f.write_text("data_AF\n", encoding="utf-8")
        return f

    monkeypatch.setattr(module, "_download_alphafold_file", _fake_af_dl)
    out_af = service.resolve_structure_input("P29474", staging_dir=tmp_path / "s3")
    assert out_af is not None and out_af.name == "AF-P29474-F1-model_v6_input.pdb"
    assert loaded and loaded[-1][1] == "AF-P29474-F1-model_v6"
    assert disabled == ["1ubq", "AF-P29474-F1-model_v6"]

    # Non-ID nonexistent filename does not fetch
    assert service.resolve_structure_input("missing_custom.pdb", staging_dir=tmp_path / "s4") is None
    assert fetched == ["1ubq"]

    # A relative path found in the folder the executable runs in is left as is
    run_dir = tmp_path / "data"
    run_dir.mkdir()
    (run_dir / "2abc.pdb").write_text("ATOM\n", encoding="utf-8")
    assert service.resolve_structure_input("2abc.pdb", base_dir=run_dir, staging_dir=tmp_path / "s5") is None

    # Substitutions are confirmed first; declining fetches nothing
    asked: list[tuple[str, str]] = []

    def decline(value, replacement):
        asked.append((value, replacement))
        return False

    with pytest.raises(module.StructureInputDeclined):
        service.resolve_structure_input("2abc.pdb", staging_dir=tmp_path / "s5", confirm=decline)
    assert asked == [("2abc.pdb", "pdb:2abc, fetched by PyMOL")]
    assert fetched == ["1ubq"]


def test_chimerax_plugin_widget_resolves_typed_id_on_load_and_run(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    from PyQt6 import QtCore, QtGui, QtWidgets

    _qt_app()
    qt = types.ModuleType("Qt")
    core_compat = types.SimpleNamespace(
        **{k: getattr(QtCore, k) for k in dir(QtCore) if not k.startswith("__")},
        Signal=QtCore.pyqtSignal,
    )
    qt.QtCore, qt.QtGui, qt.QtWidgets = core_compat, QtGui, QtWidgets
    for name, mod in (("Qt", qt), ("Qt.QtCore", core_compat), ("Qt.QtGui", QtGui), ("Qt.QtWidgets", QtWidgets)):
        monkeypatch.setitem(sys.modules, name, mod)

    bundle = tmp_path / "cx_typed_bundle"
    for item in CHIMERAX_TEMPLATE.rglob("*"):
        rel = item.relative_to(CHIMERAX_TEMPLATE)
        target = bundle / rel
        if item.is_dir():
            target.mkdir(parents=True, exist_ok=True)
        else:
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(item.read_bytes())
    for rel, code in _generator(env={}).generate_codes().items():
        (bundle / rel).write_text(code, encoding="utf-8")

    pkg_name = "cx_typed_widget_test_pkg"
    for key in [k for k in sys.modules if k == pkg_name or k.startswith(pkg_name + ".")]:
        monkeypatch.delitem(sys.modules, key)
    pkg = types.ModuleType(pkg_name)
    pkg.__path__ = [str(bundle / "src")]
    monkeypatch.setitem(sys.modules, pkg_name, pkg)
    gui_mod = importlib.import_module(f"{pkg_name}.gui")

    models: list = []
    session = types.SimpleNamespace(
        models=types.SimpleNamespace(list=lambda **_kw: list(models)),
        logger=types.SimpleNamespace(status=lambda *_a, **_kw: None),
    )

    fetch_calls: list[tuple[str, bool]] = []

    def _fake_fetch(self, spec, staging_dir=None, *, hide=True):
        fetch_calls.append((spec, hide))
        db, ident = gui_mod.ChimeraXService.__module__ and (spec, spec)
        m = types.SimpleNamespace(id_string="1", name=f"{spec}.cif", filename=f"/cache/{spec}.cif", deleted=False, atoms=[1])
        models.append(m)
        out = tmp_path / f"fetched_{ident.replace(':', '_')}.pdb"
        out.write_text("ATOM\n", encoding="utf-8")
        return {"id": "1", "name": m.name, "filename": m.filename, "label": f"#1: {m.name}", "model": m}, out

    monkeypatch.setattr(gui_mod.ChimeraXService, "fetch_structure", _fake_fetch)

    w = gui_mod.PluginWidget(session)
    # Typing '1vfb' and clicking Load fetches it visibly (hide=False) and populates the entry
    w.builder.vars["filename_0"].setText("1vfb")
    w.load_file_to_viewer("filename_0")
    assert w.builder.vars["filename_0"].text().endswith("fetched_1vfb.pdb")
    assert fetch_calls == [("1vfb", False)]

    # At Run, typing '1ubq.pdb' fetches it hidden (hide=True) only after the user agrees
    asked: list[tuple[str, str, str]] = []
    answer = {"value": False}

    def _confirm(key, value, replacement):
        asked.append((key, value, replacement))
        return answer["value"]

    monkeypatch.setattr(w, "_confirm_structure_input", _confirm)
    w.builder.vars["filename_0"].setText("1ubq.pdb")
    assert not w._refresh_viewer_exports()  # declined: the run does not start
    assert w.builder.vars["filename_0"].text() == "1ubq.pdb"
    assert asked == [("filename_0", "1ubq.pdb", "pdb:1ubq, fetched by ChimeraX")]
    assert len(models) == 1

    answer["value"] = True
    assert w._refresh_viewer_exports()
    assert w.builder.vars["filename_0"].text().endswith("fetched_1ubq.pdb.pdb")
    assert fetch_calls == [("1vfb", False), ("1ubq.pdb", True)]

    # A relative path found in the folder the executable runs in is left as is, without asking
    run_dir = tmp_path / "data"
    run_dir.mkdir()
    (run_dir / "2abc.pdb").write_text("ATOM\n", encoding="utf-8")
    monkeypatch.setattr(w, "_structure_run_dir", lambda: run_dir)
    asked.clear()
    w.builder.vars["filename_0"].setText("2abc.pdb")
    assert w._refresh_viewer_exports()
    assert w.builder.vars["filename_0"].text() == "2abc.pdb"
    assert asked == []
    w.close()


@pytest.mark.parametrize("feedback_url", ["", "https://example.org/feedback?tool=ChimeraX"])
def test_chimerax_plugin_widget_feedback_footer_keeps_designed_panel_size(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path, feedback_url: str
) -> None:
    """The footer adds height to the window, not to the scaled area: widgets keep scale 1 at the designed size."""
    from PyQt6 import QtCore, QtGui, QtWidgets

    _qt_app()
    qt = types.ModuleType("Qt")
    core_compat = types.SimpleNamespace(
        **{k: getattr(QtCore, k) for k in dir(QtCore) if not k.startswith("__")},
        Signal=QtCore.pyqtSignal,
    )
    qt.QtCore, qt.QtGui, qt.QtWidgets = core_compat, QtGui, QtWidgets
    for name, mod in (("Qt", qt), ("Qt.QtCore", core_compat), ("Qt.QtGui", QtGui), ("Qt.QtWidgets", QtWidgets)):
        monkeypatch.setitem(sys.modules, name, mod)

    gen = _generator(env={})
    gen.feedback_url = feedback_url
    bundle = tmp_path / "cx_footer_bundle"
    for item in CHIMERAX_TEMPLATE.rglob("*"):
        target = bundle / item.relative_to(CHIMERAX_TEMPLATE)
        if item.is_dir():
            target.mkdir(parents=True, exist_ok=True)
        else:
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(item.read_bytes())
    for rel, code in gen.generate_codes().items():
        (bundle / rel).write_text(code, encoding="utf-8")

    pkg_name = "cx_footer_test_pkg_" + ("with" if feedback_url else "without")
    for key in [k for k in sys.modules if k == pkg_name or k.startswith(pkg_name + ".")]:
        monkeypatch.delitem(sys.modules, key)
    pkg = types.ModuleType(pkg_name)
    pkg.__path__ = [str(bundle / "src")]
    monkeypatch.setitem(sys.modules, pkg_name, pkg)
    gui_mod = importlib.import_module(f"{pkg_name}.gui")

    session = types.SimpleNamespace(
        models=types.SimpleNamespace(list=lambda **_kw: []),
        logger=types.SimpleNamespace(status=lambda *_a, **_kw: None),
    )
    w = gui_mod.PluginWidget(session)
    designed_w, designed_h = w.scroll_area.orig_win_width, w.scroll_area.orig_win_height
    w.resize(w.sizeHint())
    w.layout().activate()
    try:
        has_footer = bool(w.findChildren(QtWidgets.QPushButton, options=QtCore.Qt.FindChildOption.FindChildrenRecursively)
                          and any("Feedback" in b.text() for b in w.findChildren(QtWidgets.QPushButton)))
        assert has_footer == bool(feedback_url)
        if feedback_url:
            assert w.sizeHint().height() > designed_h
        else:
            assert w.sizeHint() == QtCore.QSize(designed_w, designed_h)
        # The scaled area has the designed height either way
        assert w.scroll_area.height() == designed_h
    finally:
        w.close()
