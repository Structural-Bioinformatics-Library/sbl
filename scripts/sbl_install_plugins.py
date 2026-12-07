#!/usr/bin/env python3
"""Utility to install SBL plugins (VMD / PyMOL / Web) after package installation."""

from __future__ import annotations

import argparse
import os
import platform
import re
import shlex
import shutil
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Sequence, Tuple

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

# From PyQt6 6.12 / PyQt6-WebEngine 6.140 on, PyPI only ships macOS wheels tagged
# macosx_14_0. Pixi assumes macOS 13.0 unless the workspace declares a newer macOS,
# so it rejects those wheels and tries (and fails) to build PyQt6 from source.
MACOS_PYQT6_PACKAGES = ("pyqt6", "pyqt6-webengine")
MACOS_PYQT6_MIN_VERSION = (14, 0)
MACOS_PYQT6_LEGACY_PIN = "<6.12"
MACOS_SUBDIRS = ("osx-arm64", "osx-64")
# Rich platform entries ({ name, platform, macos }) replaced [system-requirements]
# in pixi 0.71; older pixi only understands [system-requirements].
PIXI_RICH_PLATFORMS_VERSION = (0, 71)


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

        if self._chimerax_requested():
            _debug("Installing CHIMERAX plugins...")
            self._install_chimerax_plugins()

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

        missing = [
            package
            for package in PYPI_RUNTIME_DEPENDENCIES
            if not self._pypi_dependency_present(manifest, package)
        ]
        pin_pyqt6 = False
        if sys.platform == "darwin" and any(
            package in MACOS_PYQT6_PACKAGES for package in missing
        ):
            pin_pyqt6 = not self._ensure_macos_system_requirement(
                manifest_path, manifest
            )

        for package in PYPI_RUNTIME_DEPENDENCIES:
            if self._pypi_dependency_present(manifest, package):
                continue
            spec = package
            if pin_pyqt6 and package in MACOS_PYQT6_PACKAGES:
                spec = f"{package}{MACOS_PYQT6_LEGACY_PIN}"
            cmd = ["pixi", "add", spec, "--pypi"]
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

    def _ensure_macos_system_requirement(
        self,
        manifest_path: Path,
        manifest: Dict[str, object],
    ) -> bool:
        """Make pixi accept the macosx_14_0 PyQt6 wheels.

        Returns True when every macOS platform of the workspace targets macOS >= 14
        (already declared or just added), False when PyQt6 must be pinned instead.
        """
        requirements = self._macos_platform_requirements(manifest)
        too_old = [
            f"{label} (macos = {version!r})"
            for label, version in requirements
            if version is not None
            and self._version_tuple(version) < MACOS_PYQT6_MIN_VERSION
        ]
        if too_old:
            _debug(
                f"pixi.toml targets an older macOS for {', '.join(too_old)}; "
                f"pinning PyQt6 packages to {MACOS_PYQT6_LEGACY_PIN}.",
            )
            return False
        if requirements and all(version is not None for _, version in requirements):
            return True

        host = self._host_macos_version()
        if host is None or host < MACOS_PYQT6_MIN_VERSION:
            _debug(
                "macOS older than 14 (or undetectable); pinning PyQt6 packages to "
                f"{MACOS_PYQT6_LEGACY_PIN} so pixi can use prebuilt wheels.",
            )
            return False

        version = ".".join(str(part) for part in MACOS_PYQT6_MIN_VERSION)
        pixi_version = self._pixi_version()
        try:
            if pixi_version is not None and pixi_version >= PIXI_RICH_PLATFORMS_VERSION:
                text = self._rewrite_macos_platforms(manifest_path.read_text(), version)
                updated = self._load_manifest_text(text) if text else None
                if updated is None or not all(
                    found is not None
                    and self._version_tuple(found) >= MACOS_PYQT6_MIN_VERSION
                    for _, found in self._macos_platform_requirements(updated)
                ):
                    _debug(
                        "Could not declare macOS 14 on the workspace platforms; "
                        f"pinning PyQt6 packages to {MACOS_PYQT6_LEGACY_PIN}.",
                    )
                    return False
                _debug(
                    f"Declaring macos = \"{version}\" on the macOS entries of "
                    f"platforms in {manifest_path}",
                )
                manifest_path.write_text(text)
            else:
                _debug(
                    f"Adding [system-requirements] macos = \"{version}\" to {manifest_path}",
                )
                self._append_macos_requirement(manifest_path, version)
        except OSError as exc:
            _debug(f"Could not update {manifest_path}: {exc}")
            return False
        return True

    @staticmethod
    def _macos_platform_requirements(
        manifest: Dict[str, object],
    ) -> List[Tuple[str, str | None]]:
        """(label, declared macOS version or None) for each macOS workspace platform."""
        system = manifest.get("system-requirements")
        default = None
        if isinstance(system, dict) and "macos" in system:
            default = str(system["macos"])
        table = manifest.get("workspace") or manifest.get("project") or {}
        platforms = table.get("platforms", []) if isinstance(table, dict) else []
        result: List[Tuple[str, str | None]] = []
        for entry in platforms if isinstance(platforms, list) else []:
            if isinstance(entry, str) and entry in MACOS_SUBDIRS:
                result.append((entry, default))
            elif isinstance(entry, dict) and entry.get("platform") in MACOS_SUBDIRS:
                macos = entry.get("macos")
                label = str(entry.get("name", entry["platform"]))
                result.append((label, str(macos) if macos is not None else default))
        return result

    @staticmethod
    def _pixi_version() -> tuple | None:
        try:
            output = subprocess.run(
                ["pixi", "--version"], check=True, capture_output=True, text=True
            ).stdout
        except (FileNotFoundError, subprocess.CalledProcessError):
            return None
        match = re.search(r"(\d+)\.(\d+)", output)
        return (int(match.group(1)), int(match.group(2))) if match else None

    @staticmethod
    def _rewrite_macos_platforms(text: str, version: str) -> str | None:
        """Turn plain macOS entries of [workspace].platforms into rich entries.

        "osx-arm64" becomes { name = "osx-arm64-macos14", platform = "osx-arm64",
        macos = "14.0" } (pixi rejects a rich entry named like its subdir). Other
        platforms and existing rich entries are kept. Returns None if nothing changed.
        """
        header = re.search(r"^\[(workspace|project)\][ \t]*(#.*)?$", text, re.M)
        if not header:
            return None
        next_table = re.compile(r"^\[", re.M).search(text, header.end())
        section_end = next_table.start() if next_table else len(text)
        key = re.compile(r"^[ \t]*platforms[ \t]*=[ \t]*\[", re.M).search(
            text, header.end(), section_end
        )
        if not key:
            return None

        major = version.split(".")[0]
        pieces: List[str] = []
        pos = start = key.end()
        depth = 0
        while pos < len(text):
            char = text[pos]
            if char in "\"'":
                close = pos + 1
                while close < len(text) and text[close] != char:
                    close += 2 if char == '"' and text[close] == "\\" else 1
                value = text[pos + 1 : close]
                if depth == 0 and value in MACOS_SUBDIRS:
                    pieces.append(text[start:pos])
                    pieces.append(
                        f'{{ name = "{value}-macos{major}", platform = "{value}", '
                        f'macos = "{version}" }}'
                    )
                    start = close + 1
                pos = close + 1
                continue
            if char == "#":
                newline = text.find("\n", pos)
                pos = len(text) if newline < 0 else newline
                continue
            if char == "{":
                depth += 1
            elif char == "}":
                depth -= 1
            elif char == "]" and depth == 0:
                break
            pos += 1
        if not pieces:
            return None
        return text[:key.end()] + "".join(pieces) + text[start:]

    @staticmethod
    def _load_manifest_text(text: str) -> Dict[str, object] | None:
        try:
            return tomllib.loads(text)
        except tomllib.TOMLDecodeError:  # type: ignore[attr-defined]
            return None

    @staticmethod
    def _version_tuple(version: str) -> tuple:
        parts = re.findall(r"\d+", version)
        return tuple(int(part) for part in parts[:2]) or (0,)

    @classmethod
    def _host_macos_version(cls) -> tuple | None:
        release = platform.mac_ver()[0]
        if not release or release.startswith("10.16"):
            # Python built against an old SDK may report the 10.16 compat version.
            try:
                release = subprocess.run(
                    ["sw_vers", "-productVersion"],
                    check=True,
                    capture_output=True,
                    text=True,
                ).stdout.strip()
            except (FileNotFoundError, subprocess.CalledProcessError):
                return None
        return cls._version_tuple(release) if release else None

    @staticmethod
    def _append_macos_requirement(manifest_path: Path, version: str) -> None:
        text = manifest_path.read_text()
        entry = f'macos = "{version}"\n'
        header = re.search(r"^\[system-requirements\][ \t]*(#.*)?$\n?", text, re.M)
        if header:
            text = text[: header.end()] + entry + text[header.end() :]
        else:
            if text and not text.endswith("\n"):
                text += "\n"
            text += f"\n[system-requirements]\n{entry}"
        manifest_path.write_text(text)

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
        if (not names and not self.args.chimerax) or self.args.all:
            names = ["vmd", "pymol", "web"]
        return names

    def _chimerax_requested(self) -> bool:
        """ChimeraX plugins: with --chimerax, and with --all / no platform flag when ChimeraX is found."""
        no_flag = not (self.args.vmd or self.args.pymol or self.args.web or self.args.chimerax)
        return bool(self.args.chimerax or self.args.all or no_flag)

    def _chimerax_helper(self) -> Path | None:
        """The script sbl-chimerax-plugin-install.py (installed in bin, or in the source tree)."""
        found = shutil.which("sbl-chimerax-plugin-install.py")
        candidates = [Path(found)] if found else []
        candidates.append(self.sbl_root / "Applications" / "AutoCLIP" / "scripts" / "sbl-chimerax-plugin-install.py")
        candidates.append(Path(sys.prefix) / "bin" / "sbl-chimerax-plugin-install.py")
        for candidate in candidates:
            if candidate.is_file():
                return candidate
        return None

    def _install_chimerax_plugins(self) -> None:
        """Install the ChimeraX bundles (plugins/step3_generated_code/chimerax.tar.gz) of the applications and Core packages.

        Each archive is extracted into <prefix>/<package> and installed with ChimeraX's
        'devel install'; the current environment is recorded in the plugins (--capture-env),
        so that they find the SBL programs even when ChimeraX is not started from it.
        """
        helper = self._chimerax_helper()
        if helper is None:
            _debug("sbl-chimerax-plugin-install.py not found; skipping ChimeraX plugins.")
            return
        archives = sorted(
            archive
            for kind in ("Applications", "Core")
            for archive in self.sbl_root.glob(f"{kind}/*/plugins/step3_generated_code/chimerax.tar.gz")
        )
        if not archives:
            _debug("No ChimeraX plugin archive found; skipping ChimeraX plugins.")
            return
        if not self.args.chimerax and not self.args.chimerax_exe:
            # --all / default: only if ChimeraX is installed
            import importlib.util
            spec = importlib.util.spec_from_file_location("sbl_chimerax_plugin_install", helper)
            module = importlib.util.module_from_spec(spec)
            spec.loader.exec_module(module)
            if not module.chimerax_candidates():
                _debug("ChimeraX not found; skipping ChimeraX plugins (use --chimerax-exe to give its location).")
                return
        prefix = Path(self.args.chimerax_prefix or (Path.home() / "sblchimeraxplugins")).expanduser()
        for archive in archives:
            app = archive.parents[2].name
            cmd = [sys.executable, str(helper), str(archive), "--dest", str(prefix / app), "--capture-env"]
            if self.args.chimerax_exe:
                cmd += ["--chimerax", self.args.chimerax_exe]
            if self.args.dry_run:
                cmd.append("--dry-run")
            _debug("Installing ChimeraX plugin of " + app)
            result = subprocess.run(cmd)
            if result.returncode != 0:
                _debug(f"Warning: installation of the ChimeraX plugin of {app} failed (exit {result.returncode}).")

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
            # Skip compatibility links such as python3.1 -> python3.12
            if candidate.is_symlink():
                continue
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
        description="Install SBL plugins (VMD, PyMOL, Web, ChimeraX) into user directories.",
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
        "--chimerax",
        action="store_true",
        help="Install only the ChimeraX plugins (installed into ChimeraX with 'devel install').",
    )
    parser.add_argument(
        "--chimerax-exe",
        help="ChimeraX executable or .app folder (default: CHIMERAX, PATH, usual installation folders).",
    )
    parser.add_argument(
        "--chimerax-prefix",
        help="Where to extract the ChimeraX plugins (default: $HOME/sblchimeraxplugins).",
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
        help="Install plugins for all supported platforms (default when no specific flag is passed);"
        " ChimeraX plugins are included when ChimeraX is found.",
    )
    return parser.parse_args()


def main() -> None:
    args = _parse_args()
    installer = PluginInstaller(args)
    installer.install()


if __name__ == "__main__":
    main()
