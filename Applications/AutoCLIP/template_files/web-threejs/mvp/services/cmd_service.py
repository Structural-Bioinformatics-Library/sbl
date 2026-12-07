from __future__ import annotations
from dataclasses import dataclass
from pathlib import Path
import os
import subprocess
import shutil
import shlex
import tempfile
import re
import json


_SAFE_NAME_RE = re.compile(r'[^A-Za-z0-9._-]+')


def safe_upload_name(filename: str | None, fallback: str = 'uploaded.data') -> str:
    """Return a file name safe to create in a server directory.

    Client-supplied upload names may contain path components (``../x``) or
    shell metacharacters: keep the last path component only and replace any
    character outside ``[A-Za-z0-9._-]``.
    """
    name = (filename or '').replace('\\', '/').split('/')[-1]
    name = _SAFE_NAME_RE.sub('_', name).lstrip('.')
    return name or fallback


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


def _load_output_dir_keys() -> set:
    """Widget variables marked ``isOutputDir`` in the specification (``output_dirs.json``)."""
    try:
        return set(json.loads(Path(__file__).with_name('output_dirs.json').read_text(encoding='utf-8')))
    except (OSError, ValueError, TypeError):
        return set()


OUTPUT_DIR_KEYS = _load_output_dir_keys()


def is_output_dir_key(key: str) -> bool:
    """Whether a widget gives the output directory: marked in the specification, else a known name."""
    if key in OUTPUT_DIR_KEYS:
        return True
    base = strip_index(key)
    return base in ('directory_output', 'output_dir') or any(t in base for t in ('prefix_dir', 'odir', 'odpath'))


def command_line(argv: list[str]) -> str:
    """Printable form of an argument vector (reproducibility log only)."""
    return shlex.join(argv)


@dataclass
class CmdResult:
    returncode: int
    stdout: str
    stderr: str


class CmdService:
    """Builds argument vectors from the widgets and runs them without a shell."""

    def __init__(self, upload_dir: Path | None = None, allowed_output_root: Path | None = None):
        # Uploaded files go to a private directory of this session (created lazily).
        self._upload_dir = Path(upload_dir) if upload_dir is not None else None
        self._owns_upload_dir = upload_dir is None
        self._allowed_output_root = (
            Path(allowed_output_root).expanduser().resolve()
            if allowed_output_root is not None
            else None
        )

    def upload_dir(self) -> Path:
        if self._upload_dir is None:
            self._upload_dir = Path(tempfile.mkdtemp(prefix='autoclip_uploads_'))
            self._owns_upload_dir = True
        self._upload_dir.mkdir(parents=True, exist_ok=True)
        return self._upload_dir

    def cleanup(self) -> None:
        """Remove the private upload directory created for this session."""
        if self._owns_upload_dir and self._upload_dir is not None and self._upload_dir.exists():
            shutil.rmtree(self._upload_dir, ignore_errors=True)

    def save_upload(self, widget, fallback: str = 'uploaded.data') -> Path:
        """Write an uploaded file under upload_dir() with a sanitized name."""
        path = self.upload_dir() / f'tmp_{safe_upload_name(widget.filename, fallback)}'
        with open(path, 'wb') as f:
            f.write(widget.value or b'')
        return path

    def _output_dir_from_widgets(self, widgets: dict) -> Path | None:
        from panel import widgets as pw
        for k, w in widgets.items():
            if isinstance(w, pw.TextInput) and is_output_dir_key(k):
                val = (w.value or '').strip()
                if val:
                    return Path(val)
        return None

    def detect_output_dir(self, widgets: dict) -> Path:
        output_dir = self._output_dir_from_widgets(widgets)
        if output_dir is not None:
            return output_dir
        return Path('.')

    def detect_input_file(self, widgets: dict) -> Path | None:
        from panel import widgets as pw
        input_keys = {'filename', 'ifile'}
        for k, w in widgets.items():
            if isinstance(w, pw.TextInput):
                val = (w.value or '').strip()
                base = strip_index(k)
                if val and (base in input_keys or 'fpath' in base or 'fnames' in base or 'ifpaths' in base):
                    path = Path(val).expanduser()
                    if path.is_file():
                        return path
        return None

    def detect_run_cwd(self, widgets: dict) -> Path | None:
        input_path = self.detect_input_file(widgets)
        if input_path is None:
            return None
        run_cwd = input_path.expanduser().resolve().parent
        return run_cwd if run_cwd.is_dir() else None

    def resolve_output_dir(self, widgets: dict, run_cwd: Path | None = None, fallback: Path | None = None) -> Path:
        output_dir = self._output_dir_from_widgets(widgets)
        if output_dir is None:
            return fallback or run_cwd or Path('.')
        output_dir = output_dir.expanduser()
        if not output_dir.is_absolute() and run_cwd is not None:
            return run_cwd / output_dir
        return output_dir

    def determine_exe_type(self, exe_name: str) -> tuple[bool, bool]:
        exe_lower = exe_name.lower().strip()
        tokens = exe_lower.split()
        is_py = exe_lower.endswith('.py') or (tokens and tokens[-1].endswith('.py'))
        is_exe = exe_lower.endswith('.exe')
        return is_exe, is_py

    def get_auto_flags(self, exe_name: str) -> list[str]:
        """Extract auto flags and viewer flags from `<exe> -h` output.
        Returns a conservative default if help parsing fails.
        """
        try:
            result = subprocess.run([exe_name, '-h'], capture_output=True, text=True, timeout=30)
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
                    viewer_flags.extend([flag, 'vmd'])
            return auto_flags + viewer_flags
        except Exception:
            return ['--log', '--verbose', '--output-prefix']

    def build_args(self, widgets: dict) -> list[str]:
        args: list[str] = []
        for k, w in widgets.items():
            from panel import widgets as pw
            # update_* variables are reserved for the update path and should
            # not be forwarded to the main executable.
            if isinstance(k, str) and k.startswith('update_'):
                continue
            if isinstance(w, pw.FileInput) and (strip_index(k) == 'filename' or 'fpath' in k or 'fnames' in k or 'ifpaths' in k):
                if w.filename:
                    args += [cli_flag(k), str(self.save_upload(w))]
            elif isinstance(w, pw.FileInput) and (strip_index(k) == 'ifile' or 'ifile' in k):
                if getattr(w, 'value', None):
                    args += [cli_flag(k), str(self.save_upload(w, 'uploaded_ifile.txt'))]
            elif isinstance(w, pw.FileInput):
                if w.filename:
                    args += [cli_flag(k), str(self.save_upload(w))]
            elif isinstance(w, pw.TextInput):
                val = w.value.strip()
                if val and k != 'additional_options':
                    args += [cli_flag(k), *split_value(val)]
            elif isinstance(w, (pw.IntInput, pw.FloatInput)):
                if w.value is not None and k != 'additional_options':
                    args += [cli_flag(k), str(w.value)]
            elif isinstance(w, pw.Select):
                val = (w.value or '').strip()
                if val and k != 'additional_options':
                    args += [cli_flag(k), val]
            elif isinstance(w, pw.Checkbox):
                if w.value:
                    args.append(cli_flag(k, indexed=False))
        # Allow additional options at the end
        if 'additional_options' in widgets:
            extra = widgets['additional_options'].value.strip()
            if extra:
                # split like a shell would, but never interpreted by a shell
                args.extend(split_value(extra))
        return args

    def _validate_output_dir(self, output_dir: Path) -> Path:
        """Resolve output_dir and reject unsafe system roots or paths outside allowed_output_root."""
        out_path = check_output_dir(output_dir)
        if self._allowed_output_root is not None:
            if out_path == self._allowed_output_root or not out_path.is_relative_to(self._allowed_output_root):
                raise PermissionError(
                    f'Output directory must stay within the session root ({self._allowed_output_root}).'
                )
        return out_path

    def execute(self, exe_name: str, args: list[str], output_dir: Path, run_cwd: Path | None = None) -> CmdResult:
        cmd = shlex.split(exe_name) + list(args)
        # Validate output_dir before any filesystem mutation (never swallow security errors)
        out_path = self._validate_output_dir(output_dir)
        run_cwd = run_cwd.expanduser().resolve() if run_cwd is not None else None
        skip_cleanup = (run_cwd is not None and out_path == run_cwd) or holds_working_files(out_path)

        try:
            if out_path.exists() and skip_cleanup:
                pass
            elif out_path.exists():
                # Create a versioned backup of the existing output_dir
                try:
                    parent = out_path.parent
                    base_name = out_path.name
                    existing_versions = []
                    prefix = f"{base_name}_v"
                    for sibling in parent.iterdir():
                        if sibling.is_dir() and sibling.name.startswith(prefix):
                            suffix = sibling.name[len(prefix):]
                            if suffix.isdigit():
                                existing_versions.append(int(suffix))
                    next_version = max(existing_versions) + 1 if existing_versions else 1
                    backup_dir = parent / f"{base_name}_v{next_version}"
                    shutil.copytree(out_path, backup_dir)
                    print(f'Created backup of output_dir: {backup_dir}')
                except Exception as be:
                    # Never delete files that could not be backed up.
                    raise RuntimeError(f'backup of {out_path} failed ({be}); its files are kept') from be

                # Clean the directory while preserving most .pdb files and pdb/ subdir
                for name in os.listdir(out_path):
                    path = out_path / name
                    try:
                        if path.is_file():
                            lower_name = name.lower()
                            if lower_name.endswith('.pdb'):
                                # Keep most PDB files, but remove those for previous
                                # solutions so a new run starts clean.
                                if 'solution' in lower_name:
                                    print(f'Removing solution PDB file: {path}')
                                    path.unlink()
                            else:
                                print(f'Removing file: {path}')
                                path.unlink()
                        elif path.is_dir():
                            if name != 'pdb':
                                print(f'Removing directory: {path}')
                                shutil.rmtree(path)
                    except Exception as ce:
                        print(f'Warning: cleanup of {path} failed: {ce}')
            else:
                out_path.mkdir(parents=True, exist_ok=True)
        except Exception as e:
            print(f'Warning: failed to prepare output_dir: {e}')

        run_dir = run_cwd if run_cwd is not None and run_cwd.is_dir() else None
        # Save executed command for reproducibility
        try:
            out_path.mkdir(parents=True, exist_ok=True)
            with open(out_path / 'sbl_command.txt', 'w', encoding='utf-8') as cf:
                cf.write(command_line(cmd) + '\n')
        except Exception as e:
            print(f'Failed to write sbl_command.txt: {e}')
        pdb_src = (run_dir / 'pdb') if run_dir is not None else Path('pdb')
        pdb_dst = out_path / 'pdb'
        if pdb_src.is_dir() and pdb_src.resolve() != pdb_dst.resolve():
            shutil.copytree(pdb_src, pdb_dst, dirs_exist_ok=True)
        print(f"Executing command: {command_line(cmd)}")
        result = subprocess.run(
            cmd,
            cwd=str(run_dir) if run_dir is not None else None,
            capture_output=True,
            text=True,
        )
        return CmdResult(returncode=result.returncode, stdout=result.stdout, stderr=result.stderr)

    def run_post(self, post_script: str, base_dir: Path, post_dir: Path) -> None:
        post_dir = Path(post_dir).expanduser().resolve()
        if post_dir.exists():
            # Create a versioned backup of the existing post_dir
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

            print(f"Removing existing post-analysis directory: {post_dir}")
            shutil.rmtree(post_dir)

        post_dir.mkdir(parents=True, exist_ok=True)
        post_cmd = shlex.split(post_script) + ['-d', str(base_dir), '-p', str(post_dir), '--viewer', 'threejs']
        print(f"Running post-analysis command: {command_line(post_cmd)}")
        subprocess.run(post_cmd, check=True)

    def run_main_and_maybe_post(self, exe_name: str, widgets: dict, post_script: str | None) -> dict:
        """Run the main command assembled from widgets, maybe run post-analysis.

        Returns dict with keys:
          - output_dir: Path
          - result: CmdResult
          - post_dir: Optional[Path]
          - is_py: bool
        """
        run_cwd = self.detect_run_cwd(widgets)
        if self._allowed_output_root is not None and self._output_dir_from_widgets(widgets) is None:
            # Remote mode, no output option: the CLI runs and writes inside the session root.
            run_cwd = self._allowed_output_root / 'run'
            shutil.rmtree(run_cwd, ignore_errors=True)
            run_cwd.mkdir(parents=True)
        output_dir = self.resolve_output_dir(widgets, run_cwd=run_cwd, fallback=run_cwd)
        args = self.build_args(widgets)

        is_exe, is_py = self.determine_exe_type(exe_name)
        if is_exe and not is_py:
            args.extend(self.get_auto_flags(exe_name))

        result = self.execute(exe_name, args, output_dir, run_cwd=run_cwd)
        self._last_run_cwd = run_cwd
        self._last_output_dir = Path(output_dir).expanduser().resolve()

        if is_py:
            try:
                (output_dir / 'output.log').write_text(
                    (result.stdout or '') + (('\n[stderr]\n' + result.stderr) if result.stderr else ''),
                    encoding='utf-8'
                )
            except Exception:
                pass

        post_dir: Path | None = None
        if result.returncode == 0 and post_script:
            post_dir = output_dir / 'post'
            self.run_post(post_script, output_dir, post_dir)

        return {
            'output_dir': output_dir,
            'result': result,
            'post_dir': post_dir,
            'is_py': is_py,
        }

    def _collect_update_args(self, widgets: dict) -> list[str]:
        from panel import widgets as pw
        update_args: list[str] = []
        for k, w in widgets.items():
            if not k.startswith('update_'):
                continue
            if k in CLI_FLAGS:
                flag = CLI_FLAGS[k]
            else:
                base = strip_index(k[len('update_'):]).replace('_', '-')
                prefix = '--' if len(base) > 1 else '-'
                flag = f'{prefix}{base}'
            if hasattr(w, 'value'):
                val = getattr(w, 'value')
                if isinstance(w, pw.TextInput):
                    sval = (val or '').strip()
                    if sval:
                        update_args += [flag, *split_value(sval)]
                elif isinstance(w, (pw.IntInput, pw.FloatInput)):
                    if val is not None:
                        update_args += [flag, str(val)]
                elif isinstance(w, pw.Select):
                    sval = (val or '').strip()
                    if sval:
                        update_args += [flag, sval]
                elif isinstance(w, pw.Checkbox):
                    if bool(val):
                        update_args.append(flag)
        return update_args

    def run_update(self, post_script: str, widgets: dict) -> dict:
        """Run post-analysis update with collected update_* args.

        Returns dict with keys: result: CmdResult, post_dir: Path
        """
        if not post_script:
            raise ValueError('post_script is required for update')
        output_dir = self.resolve_output_dir(
            widgets,
            run_cwd=getattr(self, '_last_run_cwd', None),
            fallback=getattr(self, '_last_output_dir', None),
        )
        if not output_dir or not output_dir.exists():
            raise FileNotFoundError('Output directory not found; run main analysis first')

        post_dir = (output_dir / 'post').expanduser().resolve()
        if post_dir.exists():
            # Create a versioned backup of the existing post_dir before update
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

        # optional copy of ./pdb into output_dir/pdb
        try:
            if os.path.isdir('./pdb'):
                shutil.copytree('./pdb', output_dir / 'pdb')
        except Exception:
            # best-effort; ignore copy errors
            pass

        update_args = self._collect_update_args(widgets)
        update_cmd = shlex.split(post_script) + ['-d', str(output_dir), '-p', str(post_dir), '--viewer', 'threejs'] + update_args

        proc = subprocess.run(update_cmd, capture_output=True, text=True)
        result = CmdResult(returncode=proc.returncode, stdout=proc.stdout, stderr=proc.stderr)
        return {'result': result, 'post_dir': post_dir}
