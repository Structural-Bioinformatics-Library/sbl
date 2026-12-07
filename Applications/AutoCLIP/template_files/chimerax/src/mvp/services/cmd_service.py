"""Command execution service for the ChimeraX plugin.

Commands run outside ChimeraX's own Python: they get the SBL environment captured
when the plugin was generated (see ChimeraXConfig.env_overrides). The SBL executables
write VMD scripts (their viewer flags are set to 'vmd', as for the VMD plugin) and the
post-analysis (--viewer chimerax) converts the VMD scene into post/1_chimerax.py, so that
ChimeraX shows the same molecules as VMD.
"""

from __future__ import annotations
from dataclasses import dataclass
from pathlib import Path
import os
import subprocess
import shutil
import tempfile
import shlex
import signal
import threading
import re
import json
from Qt import QtWidgets
import sys

# Import Qt classes through ChimeraX's Qt modules
QLineEdit = QtWidgets.QLineEdit
QCheckBox = QtWidgets.QCheckBox
QComboBox = QtWidgets.QComboBox
QAbstractSpinBox = QtWidgets.QAbstractSpinBox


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


# Variables set by ChimeraX for its embedded Python that must not leak into SBL tools.
_CHIMERAX_PYTHON_VARS = ('PYTHONHOME', 'PYTHONPATH', 'PYTHONEXECUTABLE', 'PYTHONNOUSERSITE',
                         'QT_PLUGIN_PATH', 'QT_QPA_PLATFORM_PLUGIN_PATH', 'QTWEBENGINEPROCESS_PATH')


class CmdService:
    #: Name of the host application (used in messages).
    APP_NAME = 'ChimeraX'
    #: Variables of the host's own Python environment that must not reach the SBL tools.
    DROPPED_ENV_VARS = _CHIMERAX_PYTHON_VARS
    #: Value of the --*viewer* flags of the SBL executables: their VMD scripts define the scene,
    #: converted for ChimeraX by the post-analysis.
    EXECUTABLE_VIEWER = 'vmd'

    def __init__(self, viewer: str = 'chimerax', env_overrides: dict | None = None):
        self.viewer = viewer
        self.env_overrides = dict(env_overrides or {})
        self._lock = threading.Lock()
        self._proc: subprocess.Popen | None = None
        self._cancelled = False

    # --- process control (runs may happen in a worker thread) ---------------
    def _run_process(self, cmd: list[str], cwd: Path | None = None) -> CmdResult:
        """Run an argument vector (no shell) in its own process group; cancel() stops it."""
        with self._lock:
            if self._cancelled:
                return CmdResult(returncode=-signal.SIGTERM, stdout='', stderr='Cancelled')
            proc = subprocess.Popen(cmd, cwd=str(cwd) if cwd else None, env=self.environment(),
                                    stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
                                    start_new_session=True)
            self._proc = proc
        try:
            stdout, stderr = proc.communicate()
        finally:
            with self._lock:
                self._proc = None
        return CmdResult(returncode=proc.returncode, stdout=stdout or '', stderr=stderr or '')

    def cancel(self) -> None:
        """Stop the running command (and the processes it started)."""
        with self._lock:
            self._cancelled = True
            proc = self._proc
        if proc is not None and proc.poll() is None:
            try:
                os.killpg(proc.pid, signal.SIGTERM)
            except Exception:
                proc.terminate()

    @property
    def cancelled(self) -> bool:
        return self._cancelled

    def reset(self) -> None:
        """Forget a previous cancellation before a new run."""
        with self._lock:
            self._cancelled = False

    def environment(self) -> dict:
        """Environment for SBL executables and post-analysis scripts.

        Captured values only apply where they still exist on this machine, so that a plugin
        generated elsewhere falls back to the current environment: path lists keep their
        existing entries (PATH is completed by the current PATH), single paths are dropped
        when missing.
        """
        env = {k: v for k, v in os.environ.items() if k not in self.DROPPED_ENV_VARS}
        for key, value in self.env_overrides.items():
            value = str(value)
            if key in ('PATH', 'PYTHONPATH'):
                entries = [e for e in value.split(os.pathsep) if e and os.path.isdir(e)]
                if key == 'PATH':
                    entries += [e for e in env.get('PATH', '').split(os.pathsep) if e and e not in entries]
                if entries:
                    env[key] = os.pathsep.join(entries)
            elif key in ('CONDA_PREFIX', 'SBL_DIR', 'LIBCIFPP_DATA_DIR'):
                if os.path.exists(value):
                    env[key] = value
            else:
                env[key] = value
        return env

    def check_available(self, program: str) -> None:
        """Raise FileNotFoundError with a hint if program is not found with the run environment."""
        name = program.strip().split()[0] if program.strip() else program
        if not name or os.path.isabs(name) and os.path.exists(name):
            return
        if shutil.which(name, path=self.environment().get('PATH')) is None:
            raise FileNotFoundError(
                f"'{name}' was not found from {self.APP_NAME}.\n\n"
                f"Start {self.APP_NAME} from a terminal where the SBL environment is active "
                "(e.g. after 'pixi shell' or 'conda activate')"
                + (", or regenerate the plugin there with 'sbl-autoclip.py --format chimerax' so that "
                   "the environment is recorded in the plugin." if self.APP_NAME == 'ChimeraX' else "."))

    def post_viewer(self, post_script: str) -> str:
        """Viewer for the post-analysis script: chimerax if it supports it, pymol otherwise.

        Post-analysis outputs shown in the plugin (text, tables, images) do not depend on the viewer.
        """
        if self.viewer == 'pymol':
            return 'pymol'
        try:
            result = subprocess.run(shlex.split(post_script) + ['-h'], capture_output=True, text=True,
                                    timeout=30, env=self.environment())
            if self.viewer in (result.stdout or '') + (result.stderr or ''):
                return self.viewer
        except Exception:
            pass
        return 'pymol'

    def _output_dir_from_vars(self, vars_dict: dict) -> Path | None:
        """Extract an explicitly provided output root from the Qt widget variables."""
        for k, v in vars_dict.items():
            if isinstance(v, QLineEdit):
                val = v.text().strip()
                base = strip_index(k)
                if val and (base == 'directory_output' or base == 'output_dir' or 'prefix_dir' in base or 'odir' in base or 'odpath' in base):
                    return Path(val)

        # Next, fallback to alphafold_dbrun-specific filenames parent directory
        for k, v in vars_dict.items():
            if isinstance(v, QLineEdit):
                val = v.text().strip()
                base = strip_index(k)
                if val and base == 'ifpaths':
                    # Use the parent directory of the provided filenames
                    return Path(val).parent

        return None

    def detect_output_dir(self, vars_dict: dict) -> Path:
        """Extract output directory from the Qt widget variables."""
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
            if isinstance(v, QLineEdit):
                val = v.text().strip()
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
        Only include flags that are present in the help text; viewer flags get EXECUTABLE_VIEWER.
        """
        try:
            result = subprocess.run([exe_name, '-h'], capture_output=True, text=True, timeout=30, env=self.environment())
            help_output = (result.stdout or '') + (result.stderr or '')

            candidate_flags = ['--log', '--verbose', '--output-prefix']
            auto_flags: list[str] = []
            for flag in candidate_flags:
                if flag in help_output:
                    auto_flags.append(flag)

            viewer_pattern = r'--([a-zA-Z0-9-]*viewer[a-zA-Z0-9-]*)'
            viewer_matches = re.findall(viewer_pattern, help_output, re.IGNORECASE)
            viewer_flags: list[str] = []
            for match in viewer_matches:
                flag = f'--{match}'
                if flag not in auto_flags:
                    viewer_flags.extend([flag, self.EXECUTABLE_VIEWER])

            all_auto = auto_flags + viewer_flags
            print(f'Auto-detected flags: {all_auto}')
            return all_auto
        except Exception as e:
            print(f'Failed to auto-detect flags: {e}')
            return ['--log', '--verbose', '--output-prefix']

    def build_args(self, vars_dict: dict) -> list[str]:
        """Build command line arguments from the Qt widget variables."""
        args: list[str] = []
        
        for k, v in vars_dict.items():
            # update_* variables are reserved for post/update commands and
            # should not be passed to the main executable.
            if isinstance(k, str) and k.startswith('update_'):
                continue
            if isinstance(v, QLineEdit):
                val = v.text().strip()
                if val and k != 'additional_options':
                    args += [cli_flag(k), *split_value(val)]
            elif isinstance(v, QAbstractSpinBox):
                # QSpinBox / QDoubleSpinBox: value() keeps the numeric type
                val = str(v.value()).strip()
                if val and k != 'additional_options':
                    args += [cli_flag(k), *split_value(val)]
            elif isinstance(v, QComboBox):
                val = v.currentText().strip()
                if val and k != 'additional_options':
                    args += [cli_flag(k), *split_value(val)]
            elif isinstance(v, QCheckBox):
                if v.isChecked():
                    args.append(cli_flag(k, indexed=False))
        
        # Add additional options if present
        if 'additional_options' in vars_dict:
            extra = vars_dict['additional_options']
            if isinstance(extra, QLineEdit):
                extra_text = extra.text().strip()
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
            if output_dir.exists() and skip_cleanup:
                pass
            elif output_dir.exists():
                # Create a versioned backup of the existing output_dir
                try:
                    parent = output_dir.parent
                    base_name = output_dir.name
                    existing_versions = []
                    prefix = f"{base_name}_v"
                    for sibling in parent.iterdir():
                        if sibling.is_dir() and sibling.name.startswith(prefix):
                            suffix = sibling.name[len(prefix):]
                            if suffix.isdigit():
                                existing_versions.append(int(suffix))
                    next_version = max(existing_versions) + 1 if existing_versions else 1
                    backup_dir = parent / f"{base_name}_v{next_version}"
                    shutil.copytree(output_dir, backup_dir)
                    print(f'Created backup of output_dir: {backup_dir}')
                except Exception as be:
                    # Never delete files that could not be backed up.
                    raise RuntimeError(f'backup of {output_dir} failed ({be}); its files are kept') from be

                # Clean the directory while preserving most .pdb files and pdb/ subdir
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
            else:
                output_dir.mkdir(parents=True, exist_ok=True)
        except Exception as e:
            print(f'Warning: failed to prepare output_dir: {e}')
        
        # Run from the input file directory if available (cwd of the process, not of ChimeraX)
        run_dir = run_cwd if run_cwd is not None and run_cwd.is_dir() else None
        if run_dir is not None:
            # Copy pdb folder to output_dir if exists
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

        print(f'Running: {command_line(cmd)}' + (f'  (in {run_dir})' if run_dir else ''))
        return self._run_process(cmd, cwd=run_dir)

    def run_post(self, post_script: str, base_dir: Path, post_dir: Path) -> CmdResult:
        """Run post-analysis script."""
        # Backup existing post_dir if present, then recreate it cleanly
        post_dir = Path(post_dir).expanduser().resolve()
        if post_dir.exists():
            try:
                parent = post_dir.parent
                base_name = post_dir.name
                existing_versions = []
                prefix = f"{base_name}_v"
                for sibling in parent.iterdir():
                    if sibling.is_dir() and sibling.name.startswith(prefix):
                        suffix = sibling.name[len(prefix):]
                        if suffix.isdigit():
                            existing_versions.append(int(suffix))
                next_version = max(existing_versions) + 1 if existing_versions else 1
                backup_dir = parent / f"{base_name}_v{next_version}"
                shutil.copytree(post_dir, backup_dir)
                print(f'Created backup of post_dir: {backup_dir}')
            except Exception as be:
                print(f'Warning: failed to backup post_dir {post_dir}: {be}')

            shutil.rmtree(post_dir)

        post_dir.mkdir(parents=True, exist_ok=True)
        
        post_cmd = shlex.split(post_script) + ['-d', str(base_dir), '-p', str(post_dir), '--viewer', self.post_viewer(post_script)]
        return self._run_process(post_cmd)

    # --- runs: plan (GUI thread, reads widgets) then run (any thread) ---------
    def plan_main(self, exe_name: str, vars_dict: dict, post_script: str | None, input_file: str = '') -> dict:
        """Read the widgets and return everything needed to run (call it in the GUI thread)."""
        self.check_available(exe_name)
        run_cwd = self.detect_run_cwd(vars_dict, input_file)
        input_path = self.detect_input_file(vars_dict, input_file)
        return {
            'exe_name': exe_name,
            'post_script': post_script,
            'input_file': input_file,
            'input_path': str(input_path) if input_path else '',
            'run_cwd': run_cwd,
            'output_dir': self.resolve_output_dir(vars_dict, run_cwd=run_cwd, fallback=run_cwd),
            'args': self.build_args(vars_dict),
        }

    def run_main(self, plan: dict) -> dict:
        """Run the main command of a plan, then the post-analysis (no widget access)."""
        exe_name, post_script = plan['exe_name'], plan['post_script']
        run_cwd, output_dir = plan['run_cwd'], plan['output_dir']
        args = list(plan['args'])

        is_exe, is_py = self.determine_exe_type(exe_name)
        if is_exe and not is_py:
            args.extend(self.get_auto_flags(exe_name))

        result = self.execute(exe_name, args, output_dir, plan['input_file'], run_cwd=run_cwd)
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
        if result.returncode == 0 and post_script and not self.cancelled:
            post_dir = output_dir / 'post'
            post_result = self.run_post(post_script, output_dir, post_dir)

        return {
            'output_dir': output_dir,
            'result': result,
            'post_dir': post_dir,
            'post_result': post_result,
            'is_py': is_py,
            'input_path': plan['input_path'],
            'cancelled': self.cancelled,
        }

    def run_main_and_maybe_post(self, exe_name: str, vars_dict: dict, post_script: str | None, input_file: str = '') -> dict:
        """Run the main command assembled from variables, maybe run post-analysis (synchronous)."""
        return self.run_main(self.plan_main(exe_name, vars_dict, post_script, input_file))

    def plan_update(self, post_script: str, vars_dict: dict) -> dict:
        """Read the update_* widgets and locate the output directory (call it in the GUI thread)."""
        if not post_script:
            raise ValueError('post_script is required for update')

        output_dir = self.resolve_output_dir(
            vars_dict,
            run_cwd=getattr(self, '_last_run_cwd', None),
            fallback=getattr(self, '_last_output_dir', None),
        )
        if not output_dir or not output_dir.exists():
            raise FileNotFoundError('Output directory not found; run main analysis first')

        update_args: list[str] = []
        for k, v in vars_dict.items():
            if isinstance(k, str) and k.startswith('update_'):
                if k in CLI_FLAGS:
                    flag = CLI_FLAGS[k]
                else:
                    var_name = strip_index(k[len('update_'):]).replace('_', '-')
                    prefix = '-' if len(var_name) == 1 else '--'
                    flag = f'{prefix}{var_name}'
                if isinstance(v, QLineEdit):
                    val = v.text().strip()
                    if val:
                        update_args += [flag, *split_value(val)]
                elif isinstance(v, QAbstractSpinBox):
                    val = str(v.value()).strip()
                    if val:
                        update_args += [flag, *split_value(val)]
                elif isinstance(v, QComboBox):
                    val = v.currentText().strip()
                    if val:
                        update_args += [flag, *split_value(val)]
                elif isinstance(v, QCheckBox):
                    if v.isChecked():
                        update_args.append(flag)
        return {'post_script': post_script, 'output_dir': output_dir, 'update_args': update_args,
                'input_path': str(self.detect_input_file(vars_dict) or '')}

    def run_update_plan(self, plan: dict) -> dict:
        """Recreate post/ and rerun the post-analysis with the update arguments of a plan."""
        post_script, output_dir = plan['post_script'], plan['output_dir']
        post_dir = (output_dir / 'post').expanduser().resolve()
        if post_dir.exists():
            try:
                parent = post_dir.parent
                base_name = post_dir.name
                existing_versions = []
                prefix = f"{base_name}_v"
                for sibling in parent.iterdir():
                    if sibling.is_dir() and sibling.name.startswith(prefix):
                        suffix = sibling.name[len(prefix):]
                        if suffix.isdigit():
                            existing_versions.append(int(suffix))
                next_version = max(existing_versions) + 1 if existing_versions else 1
                backup_dir = parent / f"{base_name}_v{next_version}"
                shutil.copytree(post_dir, backup_dir)
                print(f'Created backup of post_dir (update): {backup_dir}')
            except Exception as be:
                print(f'Warning: failed to backup post_dir {post_dir} during update: {be}')

            shutil.rmtree(post_dir)

        post_dir.mkdir(parents=True, exist_ok=True)

        update_cmd = shlex.split(post_script) + ['-d', str(output_dir), '-p', str(post_dir), '--viewer', self.post_viewer(post_script)] + list(plan['update_args'])

        result = self._run_process(update_cmd)
        return {'result': result, 'post_dir': post_dir, 'output_dir': output_dir,
                'input_path': plan['input_path'], 'cancelled': self.cancelled}

    def run_update(self, post_script: str, vars_dict: dict) -> dict:
        """Run post-analysis update with collected update_* variables (synchronous).

        Invokes the post_script with --viewer chimerax (or pymol if the script does not know chimerax).
        """
        return self.run_update_plan(self.plan_update(post_script, vars_dict))
