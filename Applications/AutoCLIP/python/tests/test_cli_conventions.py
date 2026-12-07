"""Help conventions beyond argparse and boost (reviewer report: LAMMPS, MSMS, prose defaults)."""

from __future__ import annotations

import importlib.util
import json
import stat
import sys
from pathlib import Path

import pytest

PLUGIN_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PLUGIN_ROOT / "python"))
sys.path.insert(0, str(PLUGIN_ROOT / "python" / "SBL"))

from SBL.gui_ui2json_help_message_parsers import _HelpMessageParser  # noqa: E402
from SBL.gui_ui2json_input_panel import GUIInputPanelJsonGenerator  # noqa: E402


# Excerpt of `lmp -h` (LAMMPS): single-dash words, " : " separator.
LAMMPS_HELP = """
Large-scale Atomic/Molecular Massively Parallel Simulator

Usage example: lmp -var t 300 -echo screen -in in.alloy

List of command line options supported by this LAMMPS executable:

-echo none/screen/log/both  : echoing of input script (-e)
-help                       : print this help message (-h)
-in none/filename           : read input from file or stdin (default) (-i)
-log none/filename          : where to send log output (-l)
-nocite                     : disable citation reminder (-nc)
-nonbuf                     : disable screen/logfile buffering (-nb)
-suffix gpu/intel/kk/opt/omp: style suffix to apply (-sf)
-var varname value          : set index style variable (-v)
"""

# Excerpt of the MSMS usage: options sharing a prefix, "[default]" at the end.
MSMS_HELP = """
usage: msms parameters [options]
-probe_radius float : probe sphere radius, [1.5]
-density float      : surface points density, [1.0]
-surface <tses,ases>: triangulated or Analytical SES, [tses]
-no_area            : turns off the analytical surface area computation
-noh                : ignore atoms with radius 1.2
-no_rest_on_pbr     : no restart if pb. during triangulation
-no_rest            : no restart if pb. are encountered
-if filename        : sphere input file
-of filename        : output for triangulated surface
"""


def _by_flag(entries):
    return {flag: e for e in entries for flag in e["flags"]}


def test_lammps_single_dash_flags_are_kept_whole():
    _, entries = _HelpMessageParser.parse_help_message(LAMMPS_HELP)
    flags = _by_flag(entries)

    assert set(flags) == {"-echo", "-help", "-in", "-log", "-nocite", "-nonbuf", "-suffix", "-var"}
    assert flags["-in"]["arg"] is not None
    assert flags["-suffix"]["arg"] is not None
    assert flags["-nocite"]["arg"] is None
    assert flags["-help"]["arg"] is None
    assert flags["-in"]["description"].startswith("read input from file")


def test_msms_flags_with_a_common_prefix_stay_distinct():
    _, entries = _HelpMessageParser.parse_help_message(MSMS_HELP)
    flags = _by_flag(entries)

    for flag in ("-no_area", "-noh", "-no_rest_on_pbr", "-no_rest"):
        assert flag in flags and flags[flag]["arg"] is None
    assert len(entries) == 9
    assert flags["-probe_radius"]["default"] == "1.5"
    assert flags["-surface"]["default"] == "tses"
    assert flags["-if"]["arg"] is not None and flags["-if"]["default"] is None


def test_argparse_is_detected_from_the_help_text():
    argparse_help = "usage: tool [-h] [--chains CHAINS]\n\noptions:\n  -h, --help  show help\n"
    assert _HelpMessageParser.looks_like_argparse(argparse_help)
    assert not _HelpMessageParser.looks_like_argparse(MSMS_HELP)
    assert not _HelpMessageParser.looks_like_argparse(LAMMPS_HELP)


def _panel_widgets(selected, entries):
    gui = {"window": {"title": "t", "width": 100, "height": 100,
                      "children": [{"type": "Frame", "label": "Input Panel", "children": []}]}}
    generator = GUIInputPanelJsonGenerator("App", "tool", gui, "flags.txt", "", "out.json",
                                           add_additional_options=False)
    generator.add_input_gui_json(selected, entries, "header")
    rows = gui["window"]["children"][0]["children"]
    return {row["children"][0]["flag"]: row["children"] for row in rows if row["type"] == "Frame"}


def test_prose_default_is_shown_but_not_passed():
    entries = [
        {"flags": ["--chains"], "arg": "value", "default": "all", "description": "Chains to use"},
        {"flags": ["--radius"], "arg": "value", "default": "1.4", "description": "Probe radius"},
        {"flags": ["--odir"], "arg": "value", "default": "results", "description": "Output directory"},
        {"flags": ["--mode"], "arg": "value", "default": "fast", "description": "Mode", "choices": ["fast", "slow"]},
    ]
    selected = [
        "--chains",
        {"flag": "--radius", "entry_type": "isSpin:0||0.1"},
        "--odir",
        "--mode",
    ]
    widgets = _panel_widgets(selected, entries)

    chains = widgets["--chains"]
    assert "defaultvalue" not in chains[0]  # empty: the CLI applies "all" itself
    assert "(default: all)" in chains[-1]["hint"]
    assert widgets["--radius"][0]["defaultvalue"] == "1.4"  # a number
    assert widgets["--odir"][0]["defaultvalue"] == "results"  # the plugin reads the results there
    assert widgets["--mode"][0]["defaultvalue"] == "fast"  # one of the choices


def test_flags_file_default_still_wins():
    entries = [{"flags": ["--chains"], "arg": "value", "default": "all", "description": "Chains"}]
    widgets = _panel_widgets([{"flag": "--chains", "default": "A"}], entries)
    assert widgets["--chains"][0]["defaultvalue"] == "A"


def _load_web_cmd_service(services_dir: Path):
    src = PLUGIN_ROOT / "template_files" / "web-ngljs" / "mvp" / "services" / "cmd_service.py"
    target = services_dir / "cmd_service.py"
    target.write_text(src.read_text())
    spec = importlib.util.spec_from_file_location(f"cmd_service_{id(services_dir)}", target)
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module  # needed by @dataclass
    spec.loader.exec_module(module)
    return module


def test_generated_web_plugin_passes_the_literal_flags(tmp_path: Path, monkeypatch):
    """From an MSMS-like help to the argument list of the generated web plugin."""
    import panel as pn
    from gui_codegen import CodeGenerator

    exe = tmp_path / "msms_like"
    exe.write_text("#!/bin/sh\ncat <<'EOF'\n" + MSMS_HELP + "EOF\n")
    exe.chmod(exe.stat().st_mode | stat.S_IEXEC)
    flags_file = tmp_path / "selected_flags.txt"
    flags_file.write_text("-probe_radius\n-no_area\n-noh\n")

    gui = {"window": {"title": "t", "width": 400, "height": 300,
                      "children": [{"type": "Frame", "label": "Input Panel", "children": []}]}}
    spec = tmp_path / "spec.json"
    GUIInputPanelJsonGenerator("MSMS", str(exe), gui, str(flags_file), "", str(spec),
                               add_additional_options=False).generate()

    monkeypatch.setenv("SBL_DIR", str(PLUGIN_ROOT.parents[1]))
    codes = CodeGenerator.generate_codes(str(spec), "web-ngljs", str(exe))
    cli_flags = json.loads(codes["mvp/services/cli_flags.json"])
    assert cli_flags["probe_radius_0"] == "-probe_radius"
    assert cli_flags["_no_area"] == "-no_area"

    services = tmp_path / "mvp" / "services"
    services.mkdir(parents=True)
    (services / "cli_flags.json").write_text(codes["mvp/services/cli_flags.json"])
    service = _load_web_cmd_service(services).CmdService(tmp_path / "uploads")

    args = service.build_args({
        "probe_radius_0": pn.widgets.TextInput(value="1.4"),
        "_no_area": pn.widgets.Checkbox(value=True),
        "_noh": pn.widgets.Checkbox(value=False),
    })
    assert args == ["-probe_radius", "1.4", "-no_area"]


def test_index_suffix_beyond_nine_is_stripped(tmp_path: Path):
    import panel as pn

    service = _load_web_cmd_service(tmp_path).CmdService(tmp_path / "uploads")
    args = service.build_args({"alpha_12": pn.widgets.TextInput(value="0")})
    assert args == ["--alpha", "0"]
