from __future__ import annotations
from dataclasses import dataclass
from pathlib import Path
import os
import subprocess
import shutil
import re


@dataclass
class CmdResult:
    returncode: int
    stdout: str
    stderr: str


class CmdService:
    def detect_output_dir(self, widgets: dict) -> Path:
        from panel import widgets as pw
        # Look for common keys like directory_output_0, output_dir_*, *prefix_dir*
        for k, w in widgets.items():
            if isinstance(w, pw.TextInput):
                val = (w.value or '').strip()
                base = k[:-2] if len(k) > 2 else k
                if val and (base == 'directory_output' or base == 'output_dir' or 'prefix_dir' in base or 'odir' in base or 'odpath' in base):
                    return Path(val)
        return Path('.')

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
                    viewer_flags.append(f'{flag} vmd')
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
            if isinstance(w, pw.FileInput) and (k[:-2] == 'filename' or 'fpath' in k or 'fnames' in k or 'ifpaths' in k):
                if w.filename:
                    pdb_file = f"tmp_{w.filename}"
                    with open(pdb_file, 'wb') as f:
                        f.write(w.value)
                    args.append(f"--{k[:-2].replace('_', '-')} ./{pdb_file}")
            elif isinstance(w, pw.FileInput) and (k[:-2] == 'ifile' or 'ifile' in k):
                if getattr(w, 'value', None):
                    fname = w.filename or 'uploaded_ifile.txt'
                    tmp_name = f"tmp_{fname}"
                    with open(tmp_name, 'wb') as f:
                        f.write(w.value)
                    args.append(f"--{k[:-2].replace('_', '-')} {tmp_name}")
            elif isinstance(w, pw.TextInput):
                val = w.value.strip()
                if val and k != 'additional_options':
                    args.append(f"--{k[:-2].replace('_', '-')} {val}")
            elif isinstance(w, pw.Checkbox):
                if w.value:
                    args.append(f"{k.replace('_', '-')}")
        # Allow additional options at the end
        if 'additional_options' in widgets:
            extra = widgets['additional_options'].value.strip()
            if extra:
                args.append(extra)
        return args

    def execute(self, exe_name: str, args: list[str], output_dir: Path) -> CmdResult:
        cmd = f"{exe_name} " + ' '.join(args)
        # Normalize and validate output_dir to avoid catastrophic deletions
        try:
            out_path = Path(output_dir).expanduser().resolve()
            home_dir = Path(os.path.expanduser('~')).resolve()
            dangerous_roots = {Path('/').resolve(), home_dir}

            if out_path in dangerous_roots:
                raise RuntimeError('Unsafe output directory. HOME or root directory cannot be used as output directory.')

            if out_path.exists():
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
                    print(f'Warning: failed to backup output_dir {out_path}: {be}')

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
        
        # Save executed command for reproducibility
        try:
            os.makedirs(output_dir, exist_ok=True)
            with open(os.path.join(output_dir, 'sbl_command.txt'), 'w', encoding='utf-8') as cf:
                cf.write(cmd + '\n')
        except Exception as e:
            print(f'Failed to write sbl_command.txt: {e}')
        if os.path.isdir('./pdb'):
            shutil.copytree('./pdb', output_dir / 'pdb')
        print(f"Executing command: {cmd}")
        result = subprocess.run(
            cmd,
            shell=True,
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
        post_cmd = f"{post_script} -d {base_dir} -p {post_dir} --viewer ngl"
        print(f"Running post-analysis command: {post_cmd}")
        subprocess.run(post_cmd, shell=True, check=True)

    def run_main_and_maybe_post(self, exe_name: str, widgets: dict, post_script: str | None) -> dict:
        """Run the main command assembled from widgets, maybe run post-analysis.

        Returns dict with keys:
          - output_dir: Path
          - result: CmdResult
          - post_dir: Optional[Path]
          - is_py: bool
        """
        output_dir = self.detect_output_dir(widgets)
        args = self.build_args(widgets)

        is_exe, is_py = self.determine_exe_type(exe_name)
        if is_exe and not is_py:
            args.extend(self.get_auto_flags(exe_name))

        result = self.execute(exe_name, args, output_dir)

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
            base = k.replace('update_', '').replace('_', '-')
            base = base[:-2]
            prefix = '--' if len(base) > 1 else '-'
            if hasattr(w, 'value'):
                val = getattr(w, 'value')
                if isinstance(w, pw.TextInput):
                    sval = (val or '').strip()
                    if sval:
                        update_args.append(f'{prefix}{base} {sval}')
                elif isinstance(w, pw.Checkbox):
                    if bool(val):
                        update_args.append(f'{prefix}{base}')
        return update_args

    def run_update(self, post_script: str, widgets: dict) -> dict:
        """Run post-analysis update with collected update_* args.

        Returns dict with keys: result: CmdResult, post_dir: Path
        """
        if not post_script:
            raise ValueError('post_script is required for update')
        output_dir = self.detect_output_dir(widgets)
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
        update_cmd = f"{post_script} -d {output_dir} -p {post_dir} --viewer ngl"
        if update_args:
            update_cmd += ' ' + ' '.join(update_args)

        proc = subprocess.run(update_cmd, shell=True, capture_output=True, text=True)
        result = CmdResult(returncode=proc.returncode, stdout=proc.stdout, stderr=proc.stderr)
        return {'result': result, 'post_dir': post_dir}
