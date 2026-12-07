from __future__ import annotations
from dataclasses import dataclass
from pathlib import Path
import os
import subprocess
import shutil
import tempfile
import shlex
import re
import json
import tkinter as tk


def split_value(value: str) -> list[str]:
    """Split a text field into arguments with shell-like quoting rules.

    Multi-valued options (e.g. ``A B``) keep working, but no shell ever sees the
    text: ``A; touch x`` yields the literal arguments ``A;``, ``touch`` and ``x``.
    """
    try:
        return shlex.split(value)
    except ValueError:  # unbalanced quotes: pass the text as one argument
        return [value]



def _load_cli_flags() -> dict:
    """CLI flags as written in the help message, by widget variable.

    The generator writes them to ``cli_flags.json`` next to this module, so that
    flags such as ``-in`` or ``-no_area`` are passed exactly as the CLI expects.
    """
    try:
        return json.loads(Path(__file__).with_name('cli_flags.json').read_text(encoding='utf-8'))
    except (OSError, ValueError):
        return {}


CLI_FLAGS = _load_cli_flags()


_SYSTEM_DIRS = ('/etc', '/usr', '/var', '/bin', '/sbin', '/System', '/Library')


def check_output_dir(output_dir) -> Path:
    """Resolve an output directory; refuse the filesystem root, HOME, the temporary root and system folders."""
    out = Path(output_dir).expanduser().resolve()
    unsafe = {Path('/').resolve(), Path(os.path.expanduser('~')).resolve(), Path(tempfile.gettempdir()).resolve()}
    unsafe.update(Path(d).resolve() for d in _SYSTEM_DIRS if Path(d).exists())
    if out in unsafe:
        raise PermissionError(f'Unsafe output directory: {out}. Choose a dedicated folder.')
    return out


def holds_working_files(out: Path) -> bool:
    """Whether out is, or contains, the working directory or this plugin: a run writes there but never cleans it."""
    plugin_root = Path(__file__).resolve().parents[2]
    return any(out == p or out in p.parents for p in (Path.cwd().resolve(), plugin_root))


def strip_index(key: str) -> str:
    """Remove the ``_<n>`` suffix of a widget variable (``alpha_12`` -> ``alpha``)."""
    head, sep, tail = key.rpartition('_')
    return head if sep and tail.isdigit() else key


def cli_flag(key: str, indexed: bool = True) -> str:
    """CLI flag of a widget variable: the recorded flag, else ``--<name>``."""
    if key in CLI_FLAGS:
        return CLI_FLAGS[key]
    name = strip_index(key) if indexed else key
    return '--' + name.replace('_', '-').lstrip('-')

def command_line(argv: list[str]) -> str:
    """Printable form of an argument vector (reproducibility log only)."""
    return shlex.join(argv)


@dataclass
class CmdResult:
    returncode: int
    stdout: str
    stderr: str


class CmdService:
    def _output_dir_from_vars(self, vars_dict: dict) -> Path | None:
        """Extract an explicitly provided output root from Tkinter variables."""
        for k, v in vars_dict.items():
            if isinstance(v, tk.StringVar):
                val = v.get().strip()
                base = strip_index(k)
                if val and (base == 'directory_output' or base == 'output_dir' or 'prefix_dir' in base or 'odir' in base or 'odpath' in base):
                    return Path(val)

        # Next, fallback to alphafold_dbrun-specific filenames parent directory
        for k, v in vars_dict.items():
            if isinstance(v, tk.StringVar):
                val = v.get().strip()
                base = strip_index(k)
                if val and base == 'ifpaths':
                    # Use the parent directory of the provided filenames
                    return Path(val).parent

        return None

    def detect_output_dir(self, vars_dict: dict) -> Path:
        """Extract output directory from Tkinter variables."""
        output_dir = self._output_dir_from_vars(vars_dict)
        if output_dir is not None:
            return output_dir
        return Path('/tmp')

    def detect_input_file(self, vars_dict: dict, input_file: str = '') -> Path | None:
        """Find the primary input file path, if the GUI has one."""
        if input_file and os.path.isfile(input_file):
            return Path(input_file)
        input_keys = {'filename', 'ifile'}
        for k, v in vars_dict.items():
            if isinstance(v, tk.StringVar):
                val = v.get().strip()
                base = strip_index(k)
                if val and (base in input_keys or 'fpath' in base or 'fnames' in base or 'ifpaths' in base):
                    path = Path(val).expanduser()
                    if path.is_file():
                        return path
        return None

    def detect_run_cwd(self, vars_dict: dict, input_file: str = '') -> Path | None:
        """Use the selected input file directory as the run working directory."""
        input_path = self.detect_input_file(vars_dict, input_file)
        if input_path is None:
            return None
        run_cwd = input_path.expanduser().resolve().parent
        return run_cwd if run_cwd.is_dir() else None

    def resolve_output_dir(self, vars_dict: dict, run_cwd: Path | None = None, fallback: Path | None = None) -> Path:
        """Resolve the output root using run_cwd for relative paths."""
        output_dir = self._output_dir_from_vars(vars_dict)
        if output_dir is None:
            return fallback or run_cwd or Path('/tmp')
        output_dir = output_dir.expanduser()
        if not output_dir.is_absolute() and run_cwd is not None:
            return run_cwd / output_dir
        return output_dir

    def determine_exe_type(self, exe_name: str) -> tuple[bool, bool]:
        """Determine if executable is .exe or .py based on name."""
        exe_lower = exe_name.lower().strip()
        tokens = exe_lower.split()
        is_py = exe_lower.endswith('.py') or (tokens and tokens[-1].endswith('.py'))
        is_exe = exe_lower.endswith('.exe')
        return is_exe, is_py

    def get_auto_flags(self, exe_name: str) -> list[str]:
        """Extract auto flags and viewer flags from executable help output.

        Only include known flags that actually appear in the help text. Also extract
        any --*viewer* flags and append a default 'vmd' argument for them.
        """
        try:
            # Query help text
            result = subprocess.run([exe_name, '-h'], capture_output=True, text=True, timeout=30)
            help_output = (result.stdout or '') + (result.stderr or '')

            # Candidate flags we support; include only if present in help
            candidate_flags = ['--log', '--verbose', '--output-prefix']
            auto_flags: list[str] = []
            for flag in candidate_flags:
                if flag in help_output:
                    auto_flags.append(flag)

            # Find any viewer-related flags like --viewer or --ngl-viewer, etc.
            viewer_pattern = r'--([a-zA-Z0-9-]*viewer[a-zA-Z0-9-]*)'
            viewer_matches = re.findall(viewer_pattern, help_output, re.IGNORECASE)
            viewer_flags: list[str] = []
            for match in viewer_matches:
                flag = f'--{match}'
                if flag not in auto_flags:
                    viewer_flags.extend([flag, 'vmd'])

            all_auto = auto_flags + viewer_flags
            print(f'Auto-detected flags: {all_auto}')
            return all_auto
        except Exception as e:
            print(f'Failed to auto-detect flags: {e}')
            # Fallback to conservative defaults
            return ['--log', '--verbose', '--output-prefix']

    def build_args(self, vars_dict: dict) -> list[str]:
        """Build command line arguments from Tkinter variables."""
        args: list[str] = []
        
        for k, v in vars_dict.items():
            # update_* variables are reserved for post/update commands and
            # should not be passed to the main executable.
            if isinstance(k, str) and k.startswith('update_'):
                continue
            if isinstance(v, tk.StringVar):
                val = v.get().strip()
                if val and k != 'additional_options':
                    args += [cli_flag(k), *split_value(val)]
            elif isinstance(v, tk.BooleanVar):
                if v.get():
                    args.append(cli_flag(k, indexed=False))
        
        # Add additional options if present
        if 'additional_options' in vars_dict:
            extra = vars_dict['additional_options']
            if isinstance(extra, tk.StringVar):
                extra_text = extra.get().strip()
                if extra_text:
                    args.extend(split_value(extra_text))
        
        return args

    def execute(self, exe_name: str, args: list[str], output_dir: Path, input_file: str = '', run_cwd: Path | None = None) -> CmdResult:
        """Execute the command with given arguments."""
        cmd = shlex.split(exe_name) + list(args)

        # Validate output_dir before any filesystem mutation (never swallow security errors)
        output_dir = check_output_dir(output_dir)
        if run_cwd is None and input_file and os.path.exists(input_file):
            run_cwd = Path(input_file).expanduser().resolve().parent
        run_cwd = run_cwd.expanduser().resolve() if run_cwd is not None else None
        skip_cleanup = (run_cwd is not None and output_dir == run_cwd) or holds_working_files(output_dir)

        try:
            if not output_dir.exists():
                output_dir.mkdir(parents=True, exist_ok=True)
            elif skip_cleanup:
                pass
            else:
                # Create a backup of the existing output directory as <name>_vN
                parent = output_dir.parent
                base_name = output_dir.name
                existing_versions = []
                if parent.exists():
                    for entry in parent.iterdir():
                        if entry.is_dir() and entry.name.startswith(base_name + "_v"):
                            suffix = entry.name[len(base_name) + 2 :]
                            if suffix.isdigit():
                                existing_versions.append(int(suffix))
                next_version = (max(existing_versions) + 1) if existing_versions else 1
                backup_dir = parent / f"{base_name}_v{next_version}"
                try:
                    shutil.copytree(output_dir, backup_dir)
                    print(f"Created backup of output_dir at: {backup_dir}")
                except Exception as be:
                    # Never delete files that could not be backed up.
                    raise RuntimeError(f'backup of {output_dir} failed ({be}); its files are kept') from be

                for name in os.listdir(output_dir):
                    path = output_dir / name
                    try:
                        if path.is_file():
                            lower_name = name.lower()
                            if lower_name.endswith('.pdb'):
                                # Keep most PDB files, but remove those that correspond
                                # to previous solutions so a new run starts clean.
                                if 'solution' in lower_name:
                                    path.unlink()
                            else:
                                path.unlink()
                        elif path.is_dir():
                            if name != 'pdb':
                                shutil.rmtree(path)
                    except Exception as ce:
                        print(f'Warning: cleanup of {path} failed: {ce}')
        except Exception as e:
            print(f'Warning: failed to prepare output_dir: {e}')

        run_dir = run_cwd if run_cwd is not None and run_cwd.is_dir() else None
        if run_dir is not None:
            pdb_src = run_dir / 'pdb'
            pdb_dst = output_dir / 'pdb'
            if pdb_src.is_dir() and pdb_src.resolve() != pdb_dst.resolve():
                shutil.copytree(pdb_src, pdb_dst, dirs_exist_ok=True)

        # Save executed command into output directory for reproducibility
        try:
            os.makedirs(output_dir, exist_ok=True)
            with open(os.path.join(output_dir, 'sbl_command.txt'), 'w', encoding='utf-8') as cf:
                cf.write(command_line(cmd) + '\n')
        except Exception as e:
            print(f'Failed to write sbl_command.txt: {e}')

        print(f"Running command: {command_line(cmd)}" + (f" in directory: {run_dir}" if run_dir else ""))
        result = subprocess.run(
            cmd,
            cwd=str(run_dir) if run_dir is not None else None,
            capture_output=True,
            text=True,
        )
        return CmdResult(returncode=result.returncode, stdout=result.stdout, stderr=result.stderr)

    def run_post(self, post_script: str, base_dir: Path, post_dir: Path) -> CmdResult:
        """Run post-analysis script."""
        post_dir = post_dir.expanduser().resolve()
        if post_dir.exists():
            # Versioned backup of existing post_dir: <name>_vN next to it
            parent = post_dir.parent
            base_name = post_dir.name
            existing_versions: list[int] = []
            if parent.exists():
                for entry in parent.iterdir():
                    if entry.is_dir() and entry.name.startswith(base_name + "_v"):
                        suffix = entry.name[len(base_name) + 2 :]
                        if suffix.isdigit():
                            existing_versions.append(int(suffix))
            next_version = (max(existing_versions) + 1) if existing_versions else 1
            backup_dir = parent / f"{base_name}_v{next_version}"
            try:
                shutil.copytree(post_dir, backup_dir)
                print(f"Created backup of post_dir at: {backup_dir}")
            except Exception as be:
                print(f"Warning: failed to create backup of {post_dir}: {be}")

            shutil.rmtree(post_dir)
        post_dir.mkdir(parents=True, exist_ok=True)
        post_cmd = shlex.split(post_script) + ['-d', str(base_dir), '-p', str(post_dir), '--viewer', 'vmd']
        print(f"Running post-analysis command: {command_line(post_cmd)}")
        result = subprocess.run(post_cmd, check=True)
        files = os.listdir(post_dir)
        print(f"Post-analysis output files: {files}")
        return CmdResult(returncode=result.returncode, stdout=result.stdout, stderr=result.stderr)

    def run_main_and_maybe_post(self, exe_name: str, vars_dict: dict, post_script: str | None, input_file: str = '') -> dict:
        """Run the main command assembled from variables, maybe run post-analysis."""
        run_cwd = self.detect_run_cwd(vars_dict, input_file)
        output_dir = self.resolve_output_dir(vars_dict, run_cwd=run_cwd, fallback=run_cwd)
        print(f'Detected output directory: {output_dir}')
        args = self.build_args(vars_dict)

        is_exe, is_py = self.determine_exe_type(exe_name)
        if is_exe and not is_py:
            args.extend(self.get_auto_flags(exe_name))

        result = self.execute(exe_name, args, output_dir, input_file, run_cwd=run_cwd)
        self._last_run_cwd = run_cwd
        self._last_output_dir = Path(output_dir).expanduser().resolve()

        # If running a Python script, capture output to log file
        if is_py:
            try:
                log_content = (result.stdout or '')
                if result.stderr:
                    log_content += '\n[stderr]\n' + result.stderr
                (output_dir / 'output.log').write_text(log_content, encoding='utf-8')
            except Exception:
                pass

        post_dir: Path | None = None
        post_result: CmdResult | None = None
        if result.returncode == 0 and post_script:
            post_dir = output_dir / 'post'
            post_result = self.run_post(post_script, output_dir, post_dir)

        return {
            'output_dir': output_dir,
            'result': result,
            'post_dir': post_dir,
            'post_result': post_result,
            'is_py': is_py,
        }

    def run_update(self, post_script: str, vars_dict: dict) -> dict:
        """Run post-analysis update with collected update_* variables."""
        if not post_script:
            raise ValueError('post_script is required for update')
        output_dir = self.resolve_output_dir(
            vars_dict,
            run_cwd=getattr(self, '_last_run_cwd', None),
            fallback=getattr(self, '_last_output_dir', None),
        )
        if not output_dir or not output_dir.exists():
            raise FileNotFoundError('Output directory not found; run main analysis first')

        post_dir = (output_dir / 'post').expanduser().resolve()
        if post_dir.exists():
            # Versioned backup of existing post_dir: <name>_vN next to it
            parent = post_dir.parent
            base_name = post_dir.name
            existing_versions: list[int] = []
            if parent.exists():
                for entry in parent.iterdir():
                    if entry.is_dir() and entry.name.startswith(base_name + "_v"):
                        suffix = entry.name[len(base_name) + 2 :]
                        if suffix.isdigit():
                            existing_versions.append(int(suffix))
            next_version = (max(existing_versions) + 1) if existing_versions else 1
            backup_dir = parent / f"{base_name}_v{next_version}"
            try:
                shutil.copytree(post_dir, backup_dir)
                print(f"Created backup of post_dir (update) at: {backup_dir}")
            except Exception as be:
                print(f"Warning: failed to create backup of {post_dir} during update: {be}")

            shutil.rmtree(post_dir)
        post_dir.mkdir(parents=True, exist_ok=True)

        # Collect update panel variables
        update_args = []
        for k, v in vars_dict.items():
            if k.startswith('update_'):
                if k in CLI_FLAGS:
                    flag = CLI_FLAGS[k]
                else:
                    var_name = strip_index(k[len('update_'):]).replace('_', '-')
                    prefix = '-' if len(var_name) == 1 else '--'
                    flag = f'{prefix}{var_name}'
                if isinstance(v, tk.StringVar):
                    val = v.get().strip()
                    if val:
                        update_args += [flag, *split_value(val)]
                elif isinstance(v, tk.BooleanVar):
                    if v.get():
                        update_args.append(flag)

        update_cmd = shlex.split(post_script) + ['-d', str(output_dir), '-p', str(post_dir), '--viewer', 'vmd'] + list(update_args)

        print(f"Update command: {command_line(update_cmd)}")

        proc = subprocess.run(update_cmd, check=True)
        result = CmdResult(returncode=proc.returncode, stdout=proc.stdout, stderr=proc.stderr)
        return {'result': result, 'post_dir': post_dir}
