#!/usr/bin/env python3
"""Utility to install SBL plugins (VMD / PyMOL / Web) after package installation."""

from __future__ import annotations

import argparse
import os
import shlex
import subprocess
import sys
from pathlib import Path
from dataclasses import dataclass
from typing import Dict, List, Sequence

MODULE_NAMES = {
    "vmd": "SBL_InstallVMDPlugins.cmake",
    "pymol": "SBL_InstallPymolPlugins.cmake",
    "web": "SBL_InstallWebPlugins.cmake",
}

DEFINE_NAMES = {
    "vmd": "SBL_VMD_PLUGINS",
    "pymol": "SBL_PYMOL_PLUGINS",
    "web": "SBL_WEB_PLUGINS",
}


def _debug(message: str) -> None:
    print(f"[sbl-install-plugins] {message}")


@dataclass(frozen=True)
class PluginTarget:
    """Configuration payload for a single plugin platform."""

    name: str
    module: str
    define_key: str
    override: str | None


class PluginInstaller:
    """Object orchestrating discovery and installation of SBL plugins."""

    def __init__(self, args: argparse.Namespace) -> None:
        self.args = args
        self.targets: Sequence[PluginTarget] = self._resolve_targets()
        self.sbl_root = self._find_sbl_root()

    def install(self) -> None:
        _debug(f"Using SBL_DIR={self.sbl_root}")
        for target in self.targets:
            _debug(f"Installing {target.name.upper()} plugins...")
            defines: Dict[str, str] = {}
            if target.override:
                defines[target.define_key] = (
                    Path(target.override).expanduser().resolve().as_posix()
                )
            self._run_cmake_module(target.module, defines)

        _debug("All requested plugins installed.")

    def _resolve_targets(self) -> Sequence[PluginTarget]:
        requested = self._requested_target_names()
        configs: List[PluginTarget] = []
        for name in requested:
            configs.append(
                PluginTarget(
                    name=name,
                    module=MODULE_NAMES[name],
                    define_key=DEFINE_NAMES[name],
                    override=self._override_for(name),
                ),
            )
        return configs

    def _requested_target_names(self) -> List[str]:
        names: List[str] = []
        if self.args.vmd:
            names.append("vmd")
        if self.args.pymol:
            names.append("pymol")
        if self.args.web:
            names.append("web")
        if not names or self.args.all:
            names = ["vmd", "pymol", "web"]
        return names

    def _override_for(self, target: str) -> str | None:
        return {
            "vmd": self.args.vmd_prefix,
            "pymol": self.args.pymol_prefix,
            "web": self.args.web_prefix,
        }[target]

    @staticmethod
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

        raise SystemExit(
            "Unable to locate the SBL installation tree. Set SBL_DIR explicitly.",
        )

    def _run_cmake_module(self, module: str, extra_defines: Dict[str, str]) -> None:
        module_path = self.sbl_root / "cmake" / "Modules" / module
        if not module_path.exists():
            raise SystemExit(f"Missing CMake module: {module_path}")

        cmd: List[str] = [
            "cmake",
            f"-DSBL_DIR={self.sbl_root}",
        ]
        for key, value in extra_defines.items():
            cmd.append(f"-D{key}={value}")
        cmd.extend(["-P", str(module_path)])

        printable = " ".join(shlex.quote(part) for part in cmd)
        _debug(f"Running {printable}")
        if self.args.dry_run:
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
    installer = PluginInstaller(args)
    installer.install()


if __name__ == "__main__":
    main()
