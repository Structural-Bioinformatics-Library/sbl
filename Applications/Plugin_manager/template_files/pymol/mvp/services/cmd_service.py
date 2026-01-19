"""Command execution service for PyMol plugin."""

from __future__ import annotations
from dataclasses import dataclass
from pathlib import Path
import os
import subprocess
import shutil
import re
from pymol.Qt import QtWidgets
import sys

# Import Qt classes through pymol.Qt for PyMOL compatibility
QLineEdit = QtWidgets.QLineEdit
QCheckBox = QtWidgets.QCheckBox


@dataclass
class CmdResult:
    returncode: int
    stdout: str
    stderr: str


class CmdService:
    def detect_output_dir(self, vars_dict: dict) -> Path:
        """Extract output directory from PyQt6 variables."""
        # First, prioritize explicit output directory keys
        for k, v in vars_dict.items():
            if isinstance(v, QLineEdit):
                val = v.text().strip()
                base = k[:-2] if len(k) > 2 else k
                if val and (base == 'directory_output' or base == 'output_dir' or 'prefix_dir' in base or 'odir' in base or 'odpath' in base):
                    return Path(val)

        # Next, fallback to alphafold_dbrun-specific filenames parent directory
        for k, v in vars_dict.items():
            if isinstance(v, QLineEdit):
                val = v.text().strip()
                base = k[:-2] if len(k) > 2 else k
                if val and base == 'ifpaths':
                    # Use the parent directory of the provided filenames
                    return Path(val).parent

        # Default fallback if nothing matches
        return Path('/tmp')

    def determine_exe_type(self, exe_name: str) -> tuple[bool, bool]:
        """Determine if executable is .exe or .py based on name."""
        exe_lower = exe_name.lower().strip()
        tokens = exe_lower.split()
        is_py = exe_lower.endswith('.py') or (tokens and tokens[-1].endswith('.py'))
        is_exe = exe_lower.endswith('.exe')
        return is_exe, is_py

    def get_auto_flags(self, exe_name: str) -> list[str]:
        """Extract auto flags and viewer flags from executable help output.
        Only include flags that are present in the help text; append viewer flags with 'pymol'.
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
                    viewer_flags.append(f'{flag} pymol')

            all_auto = auto_flags + viewer_flags
            print(f'Auto-detected flags: {all_auto}')
            return all_auto
        except Exception as e:
            print(f'Failed to auto-detect flags: {e}')
            return ['--log', '--verbose', '--output-prefix']

    def build_args(self, vars_dict: dict) -> list[str]:
        """Build command line arguments from PyQt6 variables."""
        args: list[str] = []
        
        for k, v in vars_dict.items():
            # update_* variables are reserved for post/update commands and
            # should not be passed to the main executable.
            if isinstance(k, str) and k.startswith('update_'):
                continue
            if isinstance(v, QLineEdit):
                val = v.text().strip()
                if val and k != 'additional_options':
                    args.append(f'--{k[:-2].replace("_", "-")} {val}')
            elif isinstance(v, QCheckBox):
                if v.isChecked():
                    args.append(f'--{k.replace("_", "-")}')
        
        # Add additional options if present
        if 'additional_options' in vars_dict:
            extra = vars_dict['additional_options']
            if isinstance(extra, QLineEdit):
                extra_text = extra.text().strip()
                if extra_text:
                    args.append(extra_text)
        
        return args

    def execute(self, exe_name: str, args: list[str], output_dir: Path, input_file: str = '') -> CmdResult:
        """Execute the command with given arguments."""
        cmd = f"{exe_name} " + ' '.join(args)

        # Normalize and validate output_dir to avoid catastrophic deletions
        try:
            output_dir = Path(output_dir).expanduser().resolve()
            home_dir = Path(os.path.expanduser('~')).resolve()
            dangerous_roots = {Path('/').resolve(), home_dir}

            if output_dir in dangerous_roots:
                raise RuntimeError('Unsafe output directory. HOME or root directory cannot be used as output directory.')

            if output_dir.exists():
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
                    print(f'Warning: failed to backup output_dir {output_dir}: {be}')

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
        
        # Temporarily change to input file directory if available
        original_cwd = os.getcwd()
        print('Original working directory:', original_cwd)
        try:
            if input_file and os.path.exists(input_file):
                run_cwd = os.path.dirname(os.path.dirname(os.path.abspath(input_file)))
                if os.path.isdir(run_cwd):
                    os.chdir(run_cwd)
                    print('Changed working directory to:', run_cwd)
                    # Copy pdb folder to output_dir if exists
                    if os.path.exists('./pdb'):
                        shutil.copytree('./pdb', output_dir / 'pdb')
            
            # Save executed command into output directory for reproducibility
            try:
                os.makedirs(output_dir, exist_ok=True)
                with open(os.path.join(output_dir, 'sbl_command.txt'), 'w', encoding='utf-8') as cf:
                    cf.write(cmd + '\n')
            except Exception as e:
                print(f'Failed to write sbl_command.txt: {e}')

            result = subprocess.run(cmd, shell=True, capture_output=True, text=True)
            return CmdResult(returncode=result.returncode, stdout=result.stdout, stderr=result.stderr)
        finally:
            os.chdir(original_cwd)
            print('Reverted working directory to:', original_cwd)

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
        
        post_cmd = f"{post_script} -d {base_dir} -p {post_dir} --viewer pymol"
        result = subprocess.run(post_cmd, shell=True, capture_output=True, text=True)
        return CmdResult(returncode=result.returncode, stdout=result.stdout, stderr=result.stderr)

    def run_main_and_maybe_post(self, exe_name: str, vars_dict: dict, post_script: str | None, input_file: str = '') -> dict:
        """Run the main command assembled from variables, maybe run post-analysis."""
        output_dir = self.detect_output_dir(vars_dict)
        args = self.build_args(vars_dict)

        is_exe, is_py = self.determine_exe_type(exe_name)
        if is_exe and not is_py:
            args.extend(self.get_auto_flags(exe_name))

        result = self.execute(exe_name, args, output_dir, input_file)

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
        """Run post-analysis update with collected update_* variables for PyMol template.

        It finds the existing output_dir from vars_dict, clears and recreates post/, builds
        update flags from variables starting with 'update_', and invokes the post_script
        with --viewer pymol.
        """
        if not post_script:
            raise ValueError('post_script is required for update')

        output_dir = self.detect_output_dir(vars_dict)
        if not output_dir or not output_dir.exists():
            raise FileNotFoundError('Output directory not found; run main analysis first')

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

        update_args: list[str] = []
        for k, v in vars_dict.items():
            if isinstance(k, str) and k.startswith('update_'):
                var_name = k.replace('update_', '').replace('_', '-')[:-2]
                prefix = '-' if len(var_name) == 1 else '--'
                if isinstance(v, QLineEdit):
                    val = v.text().strip()
                    if val:
                        update_args.append(f'{prefix}{var_name} {val}')
                elif isinstance(v, QCheckBox):
                    if v.isChecked():
                        update_args.append(f'{prefix}{var_name}')

        update_cmd = f"{post_script} -d {output_dir} -p {post_dir} --viewer pymol"
        if update_args:
            update_cmd += ' ' + ' '.join(update_args)

        proc = subprocess.run(update_cmd, shell=True, capture_output=True, text=True)
        result = CmdResult(returncode=proc.returncode, stdout=proc.stdout, stderr=proc.stderr)
        return {'result': result, 'post_dir': post_dir}
