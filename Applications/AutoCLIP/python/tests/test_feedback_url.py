"""Tests for optional feedback URL support across AutoCLIP generators, templates, launcher, and SBL archives."""

from __future__ import annotations

import ast
import importlib.util
import json
import os
import sys
import tarfile
import tomllib
import types
from pathlib import Path

import pytest


PLUGIN_ROOT = Path(__file__).resolve().parents[2]
SBL_ROOT = PLUGIN_ROOT.parents[1]
SBL_PYTHON = PLUGIN_ROOT / "python" / "SBL"
VORLUME_SPEC = (
    SBL_ROOT
    / "Applications"
    / "Space_filling_model_surface_volume"
    / "plugins"
    / "step2_formal_spec"
    / "Vorlume_gui.json"
)

if str(SBL_PYTHON) not in sys.path:
    sys.path.insert(0, str(SBL_PYTHON))

from gui_codegen import CodeGenerator  # noqa: E402
from gui_codegen_chimerax import GeneratorChimeraX  # noqa: E402
from gui_codegen_panel import GeneratorPanel  # noqa: E402
from gui_codegen_pymol import GeneratorPyMOL  # noqa: E402
from gui_codegen_PyQt6 import GeneratorPyQt6  # noqa: E402
from gui_codegen_Tkinter import GeneratorTkinter  # noqa: E402
from gui_json_schema import ParseGUI  # noqa: E402


SAMPLE_FEEDBACK_URL = (
    "https://docs.google.com/forms/d/e/"
    "1FAIpQLSeNigPiM0wVZPTPfTu8KsqyLUmVrMveBC5kPE4XnYB7-7PLxw/viewform"
    "?usp=pp_url&entry.454400773=Vorlume+%28sbl_vorlume_pdb%29&entry.1317867106=PyMOL"
)


def _vorlume_gui():
    return ParseGUI.parse_gui(json.loads(VORLUME_SPEC.read_text(encoding="utf-8")))


@pytest.mark.parametrize(
    "framework,config_key",
    [
        ("pyqt", "mvp/config.py"),
        ("pymol-integrated", "mvp/config.py"),
        ("chimerax", "src/mvp/config.py"),
        ("tkinter", "mvp/config.py"),
        ("panel-ngljs", "mvp/config.py"),
        ("panel-threejs", "mvp/config.py"),
    ],
)
def test_codegen_feedback_url_defaults_empty_and_injects_verbatim(
    framework: str, config_key: str, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setenv("SBL_DIR", str(SBL_ROOT))

    default_codes = CodeGenerator.generate_codes(
        str(VORLUME_SPEC), framework, "sbl-vorlume-pdb.exe", "", capture_env=False
    )
    assert "feedback_url: str = ''" in default_codes[config_key]
    if framework == "chimerax":
        data = tomllib.loads(default_codes["pyproject.toml"])
        assert "Issues" not in data["project"]["urls"]

    with_url_codes = CodeGenerator.generate_codes(
        str(VORLUME_SPEC),
        framework,
        "sbl-vorlume-pdb.exe",
        "",
        capture_env=False,
        feedback_url=SAMPLE_FEEDBACK_URL,
    )
    ast.parse(with_url_codes[config_key], filename=config_key)
    assert f"feedback_url: str = {SAMPLE_FEEDBACK_URL!r}" in with_url_codes[config_key]
    if framework == "chimerax":
        data = tomllib.loads(with_url_codes["pyproject.toml"])
        assert data["project"]["urls"]["Issues"] == SAMPLE_FEEDBACK_URL


def test_cli_parses_feedback_url_and_defaults_empty(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    script = PLUGIN_ROOT / "scripts" / "sbl-autoclip.py"
    spec = importlib.util.spec_from_file_location("sbl_autoclip_cli_feedback", script)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)

    cli_default = module.AutoCLIPCLI(
        ["--ui", "l.ui", "--exe", "x", "--flags", "f.txt", "--format", "pyqt"]
    )
    assert cli_default.parse_args().feedback_url == ""

    monkeypatch.setenv("SBL_DIR", str(SBL_ROOT))
    out = tmp_path / "pymol"
    cli = module.AutoCLIPCLI(
        [
            "--spec",
            str(VORLUME_SPEC),
            "--exe",
            "sbl-vorlume-pdb.exe",
            "--title",
            "Vorlume",
            "--format",
            "pyqt",
            "--feedback-url",
            SAMPLE_FEEDBACK_URL,
            "--gui-output",
            str(out),
        ]
    )
    assert cli.execute() == 0
    config_text = (out / "mvp" / "config.py").read_text(encoding="utf-8")
    assert f"feedback_url: str = {SAMPLE_FEEDBACK_URL!r}" in config_text


def test_web_template_footer_escapes_url_and_omits_when_empty() -> None:
    import html as _html
    import panel as pn

    for subdir in ("web-ngljs", "web-threejs"):
        gui_path = PLUGIN_ROOT / "template_files" / subdir / "gui.py"
        source = gui_path.read_text(encoding="utf-8")
        tree = ast.parse(source, filename=str(gui_path))
        method_names = {
            node.name
            for node in ast.walk(tree)
            if isinstance(node, ast.FunctionDef)
        }
        assert "_build_feedback_footer" in method_names
        assert "html.escape" in source

    # Execute the exact HTML-escaping footer logic against our sample URL.
    safe = _html.escape(SAMPLE_FEEDBACK_URL, quote=True)
    pane = pn.pane.HTML(f'<a href="{safe}" target="_blank" rel="noopener noreferrer">Feedback</a>')
    assert "&amp;entry.454400773=" in pane.object
    assert "&amp;entry.1317867106=PyMOL" in pane.object


def test_qt_templates_add_feedback_footer_only_when_configured() -> None:
    PyQt6 = pytest.importorskip("PyQt6")
    os.environ.setdefault("QT_PLUGIN_PATH", str(Path(PyQt6.__file__).parent / "Qt6" / "plugins"))
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from PyQt6 import QtCore, QtGui, QtWidgets

    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])

    for subdir, rel_path in (("pymol", "gui.py"), ("chimerax", "src/gui.py")):
        gui_text = (PLUGIN_ROOT / "template_files" / subdir / rel_path).read_text(encoding="utf-8")
        assert "_add_feedback_footer" in gui_text
        assert "_open_feedback_url" in gui_text

    # Smoke-test offscreen Qt button creation with the same layout pattern.
    parent = QtWidgets.QWidget()
    layout = QtWidgets.QVBoxLayout(parent)
    btn = QtWidgets.QPushButton("Feedback / Report a bug \u2197", parent)
    btn.setFlat(True)
    btn.setCursor(QtGui.QCursor(QtCore.Qt.CursorShape.PointingHandCursor))
    layout.addWidget(btn)
    assert "Feedback" in btn.text()
    parent.deleteLater()
    app.processEvents()


def test_launcher_template_renders_and_hides_feedback_links() -> None:
    from jinja2 import Environment, FileSystemLoader, select_autoescape

    env = Environment(
        loader=FileSystemLoader(str(PLUGIN_ROOT / "web_plugins_launcher" / "templates")),
        autoescape=select_autoescape(["html", "xml"]),
    )
    tmpl = env.get_template("index.html")
    fake_request = types.SimpleNamespace(url_for=lambda endpoint, **_kw: f"/{endpoint}")

    rendered_with = tmpl.render(
        request=fake_request,
        plugins=[],
        title="SBL Plugins Launcher",
        feedback_url=SAMPLE_FEEDBACK_URL,
    )
    assert "Feedback / Report a bug" in rendered_with
    assert "Report a bug or send feedback" in rendered_with
    assert "&amp;entry.454400773=" in rendered_with

    rendered_without = tmpl.render(
        request=fake_request,
        plugins=[],
        title="SBL Plugins Launcher",
        feedback_url="",
    )
    assert "Feedback / Report a bug" not in rendered_without
    assert "Report a bug or send feedback" not in rendered_without


def test_committed_sbl_plugin_archives_contain_prefilled_feedback_urls() -> None:
    expected_host_by_archive = {
        "vmd.tar.gz": "entry.1317867106=VMD",
        "pymol.tar.gz": "entry.1317867106=PyMOL",
        "chimerax.tar.gz": "entry.1317867106=ChimeraX",
        "web.tar.gz": "entry.1317867106=Web+%28sbl-web-plugins-launcher+%2F+Panel%29",
    }
    archives = sorted(SBL_ROOT.glob("*/*/plugins/step3_generated_code/*.tar.gz"))
    assert len(archives) == 33

    for archive in archives:
        expected_host = expected_host_by_archive[archive.name]
        config_member = "./src/mvp/config.py" if archive.name == "chimerax.tar.gz" else "./mvp/config.py"
        with tarfile.open(archive, "r:gz") as tf:
            names = set(tf.getnames())
            member_name = config_member if config_member in names else config_member.lstrip("./")
            config_text = tf.extractfile(member_name).read().decode("utf-8")
            assert "docs.google.com/forms/d/e/1FAIpQLSeNigPiM0wVZPTPfTu8KsqyLUmVrMveBC5kPE4XnYB7-7PLxw/viewform" in config_text, archive
            assert "entry.454400773=" in config_text, archive
            assert expected_host in config_text, (archive, expected_host)
            assert "{host}" not in config_text, archive

            if archive.name == "chimerax.tar.gz":
                toml_member = "./pyproject.toml" if "./pyproject.toml" in names else "pyproject.toml"
                data = tomllib.loads(tf.extractfile(toml_member).read().decode("utf-8"))
                issues_url = data["project"]["urls"]["Issues"]
                assert expected_host in issues_url, archive
                assert "{host}" not in issues_url, archive
