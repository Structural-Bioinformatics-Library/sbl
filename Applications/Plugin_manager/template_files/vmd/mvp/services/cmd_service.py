from __future__ import annotations
from dataclasses import dataclass
from pathlib import Path
import os
import subprocess
import shutil
import re
import tkinter as tk
import shlex


@dataclass
class CmdResult:
    returncode: int
    stdout: str
    stderr: str


class CmdService:
    def detect_output_dir(self, vars_dict: dict) -> Path:
        """Extract output directory from Tkinter variables."""
        # First, prioritize explicit output directory keys
        for k, v in vars_dict.items():
            if isinstance(v, tk.StringVar):
                val = v.get().strip()
                base = k[:-2] if len(k) > 2 else k
                if val and (base == 'directory_output' or base == 'output_dir' or 'prefix_dir' in base or 'odir' in base or 'odpath' in base):
                    return Path(val)

        # Next, fallback to alphafold_dbrun-specific filenames parent directory
        for k, v in vars_dict.items():
            if isinstance(v, tk.StringVar):
                val = v.get().strip()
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
                    viewer_flags.append(f'{flag} vmd')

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
                    args.append(f'--{k[:-2].replace("_", "-")} {val}')
            elif isinstance(v, tk.BooleanVar):
                if v.get():
                    args.append(f'--{k.replace("_", "-")}')
        
        # Add additional options if present
        if 'additional_options' in vars_dict:
            extra = vars_dict['additional_options']
            if isinstance(extra, tk.StringVar):
                extra_text = extra.get().strip()
                if extra_text:
                    args.append(extra_text)
        
        return args

    def execute(self, exe_name: str, args: list[str], output_dir: Path, input_file: str = '') -> CmdResult:
        """Execute the command with given arguments."""
        cmd = f"{exe_name} " + ' '.join(args)
        
        try:
            # Defensive cleanup: never blindly wipe critical locations
            output_dir = Path(output_dir).expanduser().resolve()
            home_dir = Path(os.path.expanduser('~')).resolve()

            # Only perform cleanup if the output directory is not too "dangerous"
            # (e.g. user's home, filesystem root)
            dangerous_roots = {
                Path('/').resolve(),
                home_dir,
            }

            if not output_dir.exists():
                output_dir.mkdir(parents=True, exist_ok=True)
            elif output_dir not in dangerous_roots:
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
                    print(f"Warning: failed to create backup of {output_dir}: {be}")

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
                raise Exception('Unsafe output directory. HOME or root directory cannot be used as output directory.')
        except Exception as e:
            print(f'Warning: failed to prepare output_dir: {e}')
        
        # Temporarily change to input file directory if available
        original_cwd = os.getcwd()
        try:
            if input_file and os.path.exists(input_file):
                run_cwd = os.path.dirname(os.path.dirname(os.path.abspath(input_file)))
                if os.path.isdir(run_cwd):
                    os.chdir(run_cwd)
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

            print(f"Running command: {cmd} in directory: {os.getcwd()}")
            
            result = subprocess.run(cmd, shell=True, capture_output=True, text=True)
            return CmdResult(returncode=result.returncode, stdout=result.stdout, stderr=result.stderr)
        finally:
            os.chdir(original_cwd)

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
        post_cmd = f'{post_script} -d {base_dir} -p {post_dir} --viewer vmd'
        print(f"Running post-analysis command: {post_cmd}")
        result = subprocess.run(post_cmd, shell=True, check=True)
        files = os.listdir(post_dir)
        print(f"Post-analysis output files: {files}")
        return CmdResult(returncode=result.returncode, stdout=result.stdout, stderr=result.stderr)

    def run_main_and_maybe_post(self, exe_name: str, vars_dict: dict, post_script: str | None, input_file: str = '') -> dict:
        """Run the main command assembled from variables, maybe run post-analysis."""
        output_dir = self.detect_output_dir(vars_dict)
        print(f'Detected output directory: {output_dir}')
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
        output_dir = self.detect_output_dir(vars_dict)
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
                var_name = k.replace('update_', '').replace('_', '-')[:-2]
                prefix = '-' if len(var_name) == 1 else '--'
                if isinstance(v, tk.StringVar):
                    val = v.get().strip()
                    if val:
                        update_args.append(f'{prefix}{var_name} {val}')
                elif isinstance(v, tk.BooleanVar):
                    if v.get():
                        update_args.append(f'{prefix}{var_name}')

        update_cmd = f"{post_script} -d {output_dir} -p {post_dir} --viewer vmd"
        if update_args:
            update_cmd += ' ' + ' '.join(update_args)

        print(f"Update command: {update_cmd}")

        proc = subprocess.run(update_cmd, shell=True, check=True)
        result = CmdResult(returncode=proc.returncode, stdout=proc.stdout, stderr=proc.stderr)
        return {'result': result, 'post_dir': post_dir}