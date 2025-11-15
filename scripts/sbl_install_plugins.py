#!/usr/bin/env python3
"""Utility to install SBL plugins (VMD / PyMOL / Web) after package installation."""

from __future__ import annotations

import argparse
import os
import shlex
import subprocess
import sys
from pathlib import Path
from typing import Dict, List

MODULE_NAMES = {
    "vmd": "SBL_InstallVMDPlugins.cmake",
    "pymol": "SBL_InstallPymolPlugins.cmake",
    "web": "SBL_InstallWebPlugins.cmake",
}


def _debug(message: str) -> None:
    print(f"[sbl-install-plugins] {message}")


def _find_sbl_root() -> Path:
    candidates: List[Path] = []

    env_dir = os.environ.get("SBL_DIR")
    if env_dir:
        candidates.append(Path(env_dir))

    script_dir = Path(__file__).resolve().parent
    candidates.append(script_dir.parent)

    conda_prefix = os.environ.get("CONDA_PREFIX")
    if conda_prefix:
        candidates.append(Path(conda_prefix) / "share" / "SBL")

    candidates.append(Path(sys.prefix) / "share" / "SBL")

    seen = set()
    for candidate in candidates:
        candidate = candidate.expanduser()
        if candidate in seen:
            continue
        seen.add(candidate)
        modules_dir = candidate / "cmake" / "Modules"
        if modules_dir.exists():
            return candidate

    raise SystemExit("Unable to locate the SBL installation tree. Set SBL_DIR explicitly.")


def _run_cmake_module(sbl_root: Path, module: str, extra_defines: Dict[str, str], dry_run: bool) -> None:
    module_path = sbl_root / "cmake" / "Modules" / module
    if not module_path.exists():
        raise SystemExit(f"Missing CMake module: {module_path}")

    cmd: List[str] = [
        "cmake",
        f"-DSBL_DIR={sbl_root}",
    ]
    for key, value in extra_defines.items():
        cmd.append(f"-D{key}={value}")
    cmd.extend(["-P", str(module_path)])

    printable = " ".join(shlex.quote(part) for part in cmd)
    _debug(f"Running {printable}")
    if dry_run:
        return

    try:
        subprocess.run(cmd, check=True)
    except subprocess.CalledProcessError as exc:
        raise SystemExit(exc.returncode) from exc


def _parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Install SBL plugins (VMD, PyMOL, Web) into user directories.",
    )
    parser.add_argument(
        "--vmd",
        action="store_true",
        help="Install only the VMD plugins.",
    )
    parser.add_argument(
        "--pymol",
        action="store_true",
        help="Install only the PyMOL plugins.",
    )
    parser.add_argument(
        "--web",
        action="store_true",
        help="Install only the Web plugins.",
    )
    parser.add_argument(
        "--vmd-prefix",
        help="Custom destination directory for VMD plugins (default: $HOME/sblvmdplugins).",
    )
    parser.add_argument(
        "--pymol-prefix",
        help="Custom destination directory for PyMOL plugins (default: $HOME/sblpymolplugins).",
    )
    parser.add_argument(
        "--web-prefix",
        help="Custom destination directory for Web plugins (default: $HOME/sblwebplugins).",
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Print the cmake commands without executing them.",
    )
    parser.add_argument(
        "--all",
        action="store_true",
        help="Install plugins for all supported platforms (default when no specific flag is passed).",
    )
    return parser.parse_args()


def main() -> None:
    args = _parse_args()
    targets: List[str] = []
    if args.vmd:
        targets.append("vmd")
    if args.pymol:
        targets.append("pymol")
    if args.web:
        targets.append("web")
    if not targets or args.all:
        targets = ["vmd", "pymol", "web"]

    sbl_root = _find_sbl_root()
    _debug(f"Using SBL_DIR={sbl_root}")

    overrides = {
        "vmd": (args.vmd_prefix, "SBL_VMD_PLUGINS"),
        "pymol": (args.pymol_prefix, "SBL_PYMOL_PLUGINS"),
        "web": (args.web_prefix, "SBL_WEB_PLUGINS"),
    }

    for target in targets:
        module = MODULE_NAMES[target]
        extra: Dict[str, str] = {}
        override = overrides[target][0]
        key = overrides[target][1]
        if override:
            extra[key] = Path(override).expanduser().resolve().as_posix()
        _debug(f"Installing {target.upper()} plugins...")
        _run_cmake_module(sbl_root, module, extra, args.dry_run)

    _debug("All requested plugins installed.")


if __name__ == "__main__":
    main()
