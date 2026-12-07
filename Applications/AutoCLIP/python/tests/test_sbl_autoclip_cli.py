"""Regression tests for the public AutoCLIP CLI."""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path


PLUGIN_ROOT = Path(__file__).resolve().parents[2]
SBL_PYTHON = PLUGIN_ROOT / "python" / "SBL"
SCRIPT = PLUGIN_ROOT / "scripts" / "sbl-autoclip.py"

if str(SBL_PYTHON) not in sys.path:
    sys.path.insert(0, str(SBL_PYTHON))

SPEC = importlib.util.spec_from_file_location("sbl_autoclip_cli", SCRIPT)
assert SPEC is not None and SPEC.loader is not None
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)
AutoCLIPCLI = MODULE.AutoCLIPCLI


def test_parser_allows_omitting_post_script() -> None:
    cli = AutoCLIPCLI(
        [
            "--ui", "layout.ui",
            "--exe", "tool",
            "--flags", "flags.txt",
        ]
    )
    args = cli.parse_args()
    assert args.post_script == ""

    help_text = cli.parser.format_help()
    assert "sbl-autoclip.py" in help_text
    legacy_command = "sbl-" + "gui-generator.py"
    assert legacy_command not in help_text
