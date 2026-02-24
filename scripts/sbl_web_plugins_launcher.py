#!/usr/bin/env python3
"""Helper CLI to start the SBL web plugins launcher."""

from __future__ import annotations

import argparse
import importlib
import os
import shlex
import shutil
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Sequence

REQUIRED_PACKAGES: tuple[str, ...] = (
    "fastapi",
    "uvicorn",
    "jinja2",
)


def _debug(message: str) -> None:
    print(f"[sbl-web-plugins-launcher] {message}")


def _module_available(module: str) -> bool:
    try:
        importlib.import_module(module)
    except ImportError:
        return False
    return True


def _find_pixi_project_root(start_dir: Path | None = None) -> Path | None:
    start = start_dir or Path.cwd()
    for candidate in (start, *start.parents):
        if (candidate / "pixi.toml").exists():
            return candidate
    return None


@dataclass
class LauncherConfig:
    plugins_dir: Path
    pixi_project: Path | None
    skip_install: bool
    passthrough_args: Sequence[str]


class PluginLauncher:
    def __init__(self, config: LauncherConfig) -> None:
        self.config = config

    def run(self) -> int:
        self._ensure_dependencies()
        return self._start_launcher()

    def _ensure_dependencies(self) -> None:
        missing = [pkg for pkg in REQUIRED_PACKAGES if not _module_available(pkg)]
        if not missing:
            return

        if self.config.skip_install:
            _debug(
                "Missing dependencies detected ({}), but auto-install is disabled.".format(
                    ", ".join(missing),
                ),
            )
            return

        pixi_exe = shutil.which("pixi")
        if not pixi_exe:
            _debug(
                "pixi executable not found; install {} manually via `pixi add ...`.".format(
                    ", ".join(missing),
                ),
            )
            return

        workdir = self.config.pixi_project or _find_pixi_project_root()
        if not workdir:
            _debug(
                "Unable to locate pixi.toml; cannot auto-install {}.".format(
                    ", ".join(missing),
                ),
            )
            return

        cmd = [pixi_exe, "add", *missing]
        printable = " ".join(shlex.quote(part) for part in cmd)
        _debug(f"Running {printable} (cwd={workdir})")
        subprocess.run(cmd, check=True, cwd=workdir)

    def _start_launcher(self) -> int:
        launcher = self.config.plugins_dir / "launcher.py"
        if not launcher.exists():
            raise SystemExit(
                f"launcher.py not found under {self.config.plugins_dir}. Install web plugins via `sbl-install-plugins --web`.",
            )

        cmd = [sys.executable, str(launcher), *self.config.passthrough_args]
        printable = " ".join(shlex.quote(part) for part in cmd)
        _debug(f"Executing {printable} (cwd={self.config.plugins_dir})")
        try:
            completed = subprocess.run(cmd, cwd=str(self.config.plugins_dir))
        except KeyboardInterrupt:
            _debug("Keyboard interrupt received, stopping web plugins launcher.")
            return 130  # Standard Unix exit code for SIGINT
        except FileNotFoundError as exc:
            raise SystemExit(str(exc)) from exc
        return completed.returncode


def _resolve_plugins_dir(explicit: Path | None) -> Path:
    if explicit:
        return explicit.expanduser().resolve()

    env_override = os.environ.get("SBL_WEB_PLUGINS_DIR") or os.environ.get("SBL_WEB_PLUGINS")
    if env_override:
        return Path(env_override).expanduser().resolve()

    return (Path.home() / "sblwebplugins").resolve()


def _parse_args(argv: Sequence[str]) -> tuple[argparse.Namespace, Sequence[str]]:
    parser = argparse.ArgumentParser(
        description="Install any missing web launcher dependencies and start the FastAPI launcher.",
    )
    parser.add_argument(
        "--plugins-dir",
        type=Path,
        help="Override the directory containing the installed web plugins (default: ~/sblwebplugins).",
    )
    parser.add_argument(
        "--skip-install",
        action="store_true",
        help="Skip attempting to install FastAPI/Jinja2/Uvicorn via pixi even if missing.",
    )
    parser.add_argument(
        "--pixi-project",
        type=Path,
        help="Path to the pixi project whose pixi.toml should be updated if dependencies are missing.",
    )
    parser.add_argument(
        "--port", "-p",
        type=int,
        default=None,
        help=(
            "Port for the launcher to listen on (default: 8700). "
            "Can also be set via the SBL_LAUNCHER_PORT environment variable. "
            "If the chosen port is already in use, a free port is selected automatically."
        ),
    )
    parser.add_argument(
        "--host",
        default=None,
        help="Host/IP for the launcher to bind to (default: 127.0.0.1).",
    )
    parser.add_argument(
        "--mode",
        choices=["local", "remote"],
        default=None,
        help=(
            "Operating mode. 'local' (default) runs without Nginx, opening "
            "plugins directly in the browser. 'remote' is for production "
            "behind an Nginx reverse-proxy. Can also be set via the "
            "SBL_SERVER_MODE environment variable."
        ),
    )
    return parser.parse_known_args(argv)


def main(argv: Sequence[str] | None = None) -> int:
    args, remainder = _parse_args(argv or sys.argv[1:])

    # Forward --port / --host / --mode to launcher.py if provided
    forwarded: list[str] = list(remainder)
    if args.port is not None:
        forwarded.extend(["--port", str(args.port)])
    if args.host is not None:
        forwarded.extend(["--host", args.host])
    if args.mode is not None:
        forwarded.extend(["--mode", args.mode])

    config = LauncherConfig(
        plugins_dir=_resolve_plugins_dir(args.plugins_dir),
        pixi_project=args.pixi_project.expanduser().resolve() if args.pixi_project else None,
        skip_install=args.skip_install,
        passthrough_args=forwarded,
    )
    launcher = PluginLauncher(config)
    return launcher.run()


if __name__ == "__main__":
    raise SystemExit(main())
