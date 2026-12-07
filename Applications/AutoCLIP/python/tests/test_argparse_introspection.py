"""Options of Python CLIs read from the argparse parser object (reviewer optional comments 3 and 4)."""

from __future__ import annotations

import shutil
import stat
import sys
from pathlib import Path

import pytest

PLUGIN_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PLUGIN_ROOT / "python"))
sys.path.insert(0, str(PLUGIN_ROOT / "python" / "SBL"))

from SBL.gui_ui2json_help_message_parsers import _HelpMessageParser  # noqa: E402
from SBL.gui_ui2json_input_panel import GUIInputPanelJsonGenerator  # noqa: E402


SCRIPT = '''#!/usr/bin/env python3
import argparse
from pathlib import Path

parser = argparse.ArgumentParser(description="A toy analysis.")
parser.add_argument("pdb", help="input structure")
parser.add_argument("--rounds", type=int, default=3, help="number of rounds (default: %(default)s)")
parser.add_argument("--alpha", type=float, default=0.5, help="alpha value")
parser.add_argument("--scale", type=float, help="optional scale")
parser.add_argument("--radii", type=float, nargs="+", default=[1.0, 2.0], help="radii")
parser.add_argument("--mode", choices=["fast", "slow"], default="fast", help="mode")
parser.add_argument("--chains", default="all", help="chains to use")
parser.add_argument("-v", "--verbose", action="store_true", help="verbose output")
args = parser.parse_args()
Path(SIDE_EFFECT).write_text("the script ran")
'''


@pytest.fixture
def toy_cli(tmp_path: Path) -> tuple[Path, Path]:
    side_effect = tmp_path / "ran.txt"
    script = tmp_path / "toy_tool"  # no .py extension: recognized by its shebang
    script.write_text(SCRIPT.replace("SIDE_EFFECT", repr(str(side_effect))))
    script.chmod(script.stat().st_mode | stat.S_IEXEC)
    return script, side_effect


def test_parser_object_gives_types_choices_and_defaults(toy_cli):
    script, side_effect = toy_cli
    description, entries = _HelpMessageParser.introspect_argparse(str(script))
    by_flag = {e["flags"][-1]: e for e in entries}

    assert description == "A toy analysis."
    assert set(by_flag) == {"--rounds", "--alpha", "--scale", "--radii", "--mode", "--chains", "--verbose"}
    assert by_flag["--rounds"]["type"] == "int" and by_flag["--rounds"]["default"] == "3"
    assert by_flag["--rounds"]["description"] == "number of rounds (default: 3)"
    assert by_flag["--alpha"]["type"] == "float" and by_flag["--alpha"]["default"] == "0.5"
    assert by_flag["--radii"]["nargs"] == "+" and by_flag["--radii"]["default"] == "1.0 2.0"
    assert by_flag["--mode"]["choices"] == ["fast", "slow"]
    assert by_flag["--verbose"]["arg"] is None and by_flag["--verbose"]["flags"] == ["-v", "--verbose"]
    assert not side_effect.exists()  # stopped at parse_args(), before doing any work


def test_non_python_executable_falls_back_to_the_help_text(tmp_path):
    tool = tmp_path / "tool.sh"
    tool.write_text("#!/bin/sh\necho usage\n")
    tool.chmod(tool.stat().st_mode | stat.S_IEXEC)
    assert _HelpMessageParser.introspect_argparse(str(tool)) is None


def _input_widgets(script: Path, tmp_path: Path, selected: str) -> dict:
    flags_file = tmp_path / "selected_flags.txt"
    flags_file.write_text(selected)
    gui = {"window": {"title": "t", "width": 400, "height": 300,
                      "children": [{"type": "Frame", "label": "Input Panel", "children": []}]}}
    generator = GUIInputPanelJsonGenerator("Toy", str(script), gui, str(flags_file), "",
                                           str(tmp_path / "spec.json"), add_additional_options=False)
    generator.generate()
    rows = gui["window"]["children"][0]["children"]
    return {row["children"][0]["flag"]: row["children"][0] for row in rows if row["type"] == "Frame"}


def test_numeric_options_become_spin_boxes(toy_cli, tmp_path):
    script, _ = toy_cli
    widgets = _input_widgets(script, tmp_path, "--rounds\n--alpha\n--scale\n--radii\n--mode\n--chains\n")

    assert widgets["--rounds"]["type"] == "Spinbox" and widgets["--rounds"]["step"] == 1.0
    assert widgets["--rounds"]["defaultvalue"] == "3"
    assert widgets["--alpha"]["type"] == "Spinbox" and widgets["--alpha"]["step"] == 0.1
    assert widgets["--scale"]["type"] == "Entry"   # no default: a spin box would always pass a value
    assert widgets["--radii"]["type"] == "Entry"   # several values
    assert widgets["--mode"]["type"] == "Combobox" and widgets["--mode"]["values"] == ["fast", "slow"]
    assert widgets["--chains"]["type"] == "Entry"


def test_flags_file_declaration_wins_over_the_parser(toy_cli, tmp_path):
    script, _ = toy_cli
    widgets = _input_widgets(script, tmp_path, "--rounds,,,isSpin:1|10|1\n--alpha,,,isChoice:0.5|1.0\n")

    assert widgets["--rounds"]["min"] == 1.0 and widgets["--rounds"]["max"] == 10.0
    assert widgets["--alpha"]["type"] == "Combobox"


@pytest.mark.parametrize("exe", ["sbl-alphafold-dbrun.py", "sbl-misa.py", "sbl-spectraldom-run.py"])
def test_sbl_python_clis_are_read_from_their_parser(exe):
    if not shutil.which(exe):
        pytest.skip(f"{exe} not on PATH")
    result = _HelpMessageParser.introspect_argparse(exe)
    assert result is not None and result[1]


def test_argparse_suppress_default_is_not_leaked(tmp_path: Path):
    script = tmp_path / "suppress_cli.py"
    script.write_text(
        "#!/usr/bin/env python3\n"
        "import argparse\n"
        "p = argparse.ArgumentParser()\n"
        "p.add_argument('--tag', default=argparse.SUPPRESS, help='optional tag')\n"
        "p.parse_args()\n",
        encoding="utf-8",
    )
    script.chmod(script.stat().st_mode | stat.S_IEXEC)
    _, entries = _HelpMessageParser.introspect_argparse(str(script))
    by_flag = {e["flags"][-1]: e for e in entries}
    assert by_flag["--tag"]["default"] == ""

    flags_file = tmp_path / "selected_flags.txt"
    flags_file.write_text("--tag\n", encoding="utf-8")
    gui = {"window": {"title": "t", "width": 400, "height": 300,
                      "children": [{"type": "Frame", "label": "Input Panel", "children": []}]}}
    GUIInputPanelJsonGenerator("Toy", str(script), gui, str(flags_file), "",
                               str(tmp_path / "spec.json"), add_additional_options=False).generate()
    row = gui["window"]["children"][0]["children"][0]
    assert "defaultvalue" not in row["children"][0]
    assert "SUPPRESS" not in row["children"][-1]["hint"]
