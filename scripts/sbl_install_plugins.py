#!/usr/bin/env python3
"""Utility to install SBL plugins (VMD / PyMOL / Web) after package installation."""

from __future__ import annotations

import argparse
import os
import shlex
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Sequence

try:  # Python 3.11+
    import tomllib  # type: ignore[attr-defined]
except ModuleNotFoundError:  # pragma: no cover - fallback for older interpreters
    import tomli as tomllib  # type: ignore[no-redef]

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

PYPI_RUNTIME_DEPENDENCIES = (
    "pymupdf",
    "tkinterweb",
    "pyqt6",
    "pyqt6-webengine",
)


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
        self.env_root = self._detect_env_root()
        self.python_site_packages = self._locate_sbl_site_packages(self.env_root)

    def install(self) -> None:
        _debug(f"Using SBL_DIR={self.sbl_root}")

        if not self.args.dry_run:
            self._install_pypi_dependencies()

        if self.args.configure_shell_only:
            _debug("Shell-only mode requested; skipping plugin installation.")
            if self.args.dry_run:
                _debug(
                    "Dry-run requested; shell profiles would be updated in shell-only mode.",
                )
                return
            self._configure_shell_profiles()
            self._refresh_graphviz_cache()
            _debug("Shell profile configuration complete.")
            return

        for target in self.targets:
            _debug(f"Installing {target.name.upper()} plugins...")
            defines: Dict[str, str] = {}
            if target.override:
                defines[target.define_key] = (
                    Path(target.override).expanduser().resolve().as_posix()
                )
            self._run_cmake_module(target.module, defines)

        # Deploy parameter files from share/SBL/Applications/*/parameters/ into bin/parameters/
        self._install_parameters()

        if self.args.dry_run:
            _debug("Dry-run requested; skipping shell profile configuration and dot -c")
            return

        self._configure_shell_profiles()
        self._refresh_graphviz_cache()
        _debug("All requested plugins installed.")

    def _install_pypi_dependencies(self) -> None:
        project_root = self._find_pixi_project_root()
        if not project_root:
            _debug(
                "Unable to locate pixi project root (pixi.toml); skipping PyPI dependency installation.",
            )
            return

        manifest_path = project_root / "pixi.toml"
        manifest = self._load_pixi_manifest(manifest_path)
        if manifest is None:
            _debug("Failed to parse pixi.toml; skipping PyPI dependency installation.")
            return

        for package in PYPI_RUNTIME_DEPENDENCIES:
            if self._pypi_dependency_present(manifest, package):
                continue
            cmd = ["pixi", "add", package, "--pypi"]
            printable = " ".join(shlex.quote(part) for part in cmd)
            _debug(f"Installing PyPI dependency via {printable} (cwd={project_root})")
            try:
                subprocess.run(cmd, check=True, cwd=project_root)
            except FileNotFoundError:
                _debug("pixi executable not found; skipping PyPI dependency installation")
                return
            except subprocess.CalledProcessError as exc:
                raise SystemExit(exc.returncode) from exc
            manifest = self._load_pixi_manifest(manifest_path) or manifest

    @staticmethod
    def _find_pixi_project_root(start_dir: Path | None = None) -> Path | None:
        path = start_dir or Path.cwd()
        for candidate in [path, *path.parents]:
            if (candidate / "pixi.toml").exists():
                return candidate
        return None

    @staticmethod
    def _load_pixi_manifest(manifest_path: Path) -> Dict[str, object] | None:
        try:
            return tomllib.loads(manifest_path.read_text())
        except (OSError, tomllib.TOMLDecodeError):  # type: ignore[attr-defined]
            return None

    @staticmethod
    def _pypi_dependency_present(manifest: Dict[str, object], package: str) -> bool:
        section = manifest.get("pypi-dependencies")
        if isinstance(section, dict):
            return package in section
        return False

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

    @staticmethod
    def _detect_env_root() -> Path:
        env_dir = os.environ.get("PIXI_ENV_DIR")
        if os.environ.get("CONDA_PREFIX"):
            env_dir = os.environ.get("CONDA_PREFIX")
        if env_dir:
            return Path(env_dir).expanduser()
        return Path(sys.prefix).expanduser()

    @staticmethod
    def _locate_sbl_site_packages(env_root: Path) -> Path | None:
        lib_dir = env_root / "lib"
        if not lib_dir.exists():
            return None
        for candidate in sorted(lib_dir.glob("python*")):
            site_packages = candidate / "site-packages"
            if (site_packages / "SBL").exists():
                return site_packages
        return None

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

    def _configure_shell_profiles(self) -> None:
        if not self.python_site_packages:
            _debug(
                "Unable to locate SBL site-packages directory; skipping shell profile update.",
            )
            return

        python_dir = self.python_site_packages.parent.name
        env_dir = self.env_root
        site_packages = self.python_site_packages
        libcifpp_dir = env_dir / "share" / "libcifpp"

        snippet = "\n".join(
            [
                "# >>> SBL pixi environment >>>",
                f"export PIXI_ENV_DIR=\"{env_dir}\"",
                f"export PATH=\"$PIXI_ENV_DIR/bin:$PATH\"",
                f"export PYTHONPATH=\"$PIXI_ENV_DIR/lib/{python_dir}/site-packages:$PYTHONPATH\"",
                f"export PYTHONPATH=\"$PIXI_ENV_DIR/lib/{python_dir}/site-packages/SBL:$PYTHONPATH\"",
                f"export LIBCIFPP_DATA_DIR=\"{libcifpp_dir}\"",
                "# <<< SBL pixi environment <<<",
            ],
        )

        rc_path = self._determine_shell_rc()
        _debug(f"Updating {rc_path} with PIXI environment exports...")
        self._write_shell_snippet(rc_path, snippet)

    @staticmethod
    def _determine_shell_rc() -> Path:
        shell = os.environ.get("SHELL", "")
        preferred = ".zshrc" if "zsh" in shell else ".bashrc"
        rc_path = Path.home() / preferred
        if not rc_path.exists():
            rc_path.touch()
        return rc_path

    @staticmethod
    def _write_shell_snippet(rc_path: Path, snippet: str) -> None:
        start_marker = "# >>> SBL pixi environment >>>"
        end_marker = "# <<< SBL pixi environment <<<"
        existing = rc_path.read_text() if rc_path.exists() else ""

        cleaned = PluginInstaller._remove_existing_snippet(
            existing,
            start_marker,
            end_marker,
        )

        if cleaned and not cleaned.endswith("\n"):
            cleaned += "\n"

        new_content = f"{cleaned}{snippet}\n"
        rc_path.write_text(new_content)

    @staticmethod
    def _remove_existing_snippet(text: str, start: str, end: str) -> str:
        start_idx = text.find(start)
        if start_idx == -1:
            return text
        end_idx = text.find(end, start_idx)
        if end_idx == -1:
            return text
        end_idx += len(end)
        before = text[:start_idx].rstrip()
        after = text[end_idx:].lstrip("\n")
        if before and after:
            return f"{before}\n\n{after}"
        if before:
            return before + "\n"
        return after

    def _install_parameters(self) -> None:
        """Copy parameter files from share/SBL/Applications/*/parameters/ into bin/parameters/."""
        apps_root = self.sbl_root / "Applications"
        if not apps_root.is_dir():
            _debug(
                f"No Applications directory found under {self.sbl_root}; "
                "skipping parameter deployment.",
            )
            return

        bin_params = self.env_root / "bin" / "parameters"
        copied = 0
        for params_dir in sorted(apps_root.glob("*/parameters")):
            if not params_dir.is_dir():
                continue
            for src_file in sorted(params_dir.iterdir()):
                if src_file.is_file():
                    if not self.args.dry_run:
                        bin_params.mkdir(parents=True, exist_ok=True)
                        import shutil

                        shutil.copy2(src_file, bin_params / src_file.name)
                    _debug(f"  parameter: {src_file.name} -> bin/parameters/")
                    copied += 1

        if copied:
            _debug(f"Deployed {copied} parameter file(s) into {bin_params}.")
        else:
            _debug("No parameter files found to deploy.")

    @staticmethod
    def _refresh_graphviz_cache() -> None:
        try:
            subprocess.run(["dot", "-c"], check=True)
            _debug("Graphviz font cache refreshed (dot -c)")
        except FileNotFoundError:
            _debug("dot executable not found; skipping Graphviz cache refresh")
        except subprocess.CalledProcessError as exc:
            _debug(f"dot -c failed with exit code {exc.returncode}")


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
        "--configure-shell-only",
        action="store_true",
        help="Skip plugin installation and only configure shell profiles for the pixi environment.",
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
