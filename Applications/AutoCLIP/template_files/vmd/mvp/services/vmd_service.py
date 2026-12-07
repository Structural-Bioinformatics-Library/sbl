from __future__ import annotations
import json
import os
import re
import shutil
import socket
import tempfile
import urllib.request
from pathlib import Path
import tkinter as tk
from tkinter import messagebox

_STRIP_SUFFIXES = ('.pdb.gz', '.cif.gz', '.mmcif.gz', '.bcif.gz', '.ent.gz',
                   '.pdb', '.cif', '.mmcif', '.bcif', '.ent', '.pqr', '.mol2', '.sdf')

_PDB_ID_RE = re.compile(r'^(?:[0-9][A-Za-z0-9]{3}|[0-9]{5}[A-Za-z0-9]{3}|pdb_[0-9]{4}[0-9][A-Za-z0-9]{3})$', re.IGNORECASE)
_AF_ID_RE = re.compile(r'^AF-([A-Za-z0-9]+)(?:-(\d+))?-F(\d+)(?:-(?:model_)?v(\d+))?$', re.IGNORECASE)
_UNIPROT_RE = re.compile(r'^(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})(?:-\d+)?$', re.IGNORECASE)
_DB_PREFIX_RE = re.compile(r'^([A-Za-z][A-Za-z0-9_+-]{1,}):([^\s/\\]+)$')
_URL_SCHEMES = {'http', 'https', 'ftp', 'file'}

_TCL_FETCH_WEBPDB = (
    'apply {{code} {'
    'set m [mol new $code type webpdb waitfor all]; '
    'if {[molinfo $m get numatoms] <= 0} {mol delete $m; error "no atoms loaded for $code"}; '
    'return $m'
    '}}'
)

_TCL_LOAD_FILE = (
    'apply {{path} {'
    'set m [mol new $path waitfor all]; '
    'if {[molinfo $m get numatoms] <= 0} {mol delete $m; error "no atoms loaded from $path"}; '
    'return $m'
    '}}'
)


def _strip_structure_suffix(name: str) -> str:
    low = name.lower()
    for suffix in _STRIP_SUFFIXES:
        if low.endswith(suffix):
            return name[: -len(suffix)]
    return name


def _alphafold_accession(text: str) -> str | None:
    stem = _strip_structure_suffix(text.strip())
    m = _AF_ID_RE.match(stem)
    if m:
        acc, iso = m.group(1), m.group(2)
        return (f'{acc}-{iso}' if iso else acc).lower()
    if _UNIPROT_RE.match(stem):
        return stem.lower()
    return None


def parse_structure_id(text: str) -> tuple[str, str] | None:
    """Parse a structure ID (e.g. '1vfb', '1vfb.pdb', 'P29474', 'afdb:P29474') into (database, ident)."""
    raw = (text or '').strip()
    if not raw or any(ch.isspace() for ch in raw):
        return None
    if '/' in raw or '\\' in raw or raw[0] in '.~#':
        return None

    m = _DB_PREFIX_RE.match(raw)
    if m:
        db, ident = m.group(1).lower(), m.group(2)
        if db in _URL_SCHEMES:
            return None
        if db == 'afdb':
            db = 'alphafold'
        if db in {'pdb', 'pdbe', 'pdbj', 'pdb_redo', 'redo', 'alphafold'}:
            ident = _strip_structure_suffix(ident)
        if db in {'pdb', 'pdbe', 'pdbj'} and ident.lower().startswith('pdb_') and len(ident) == 12:
            ident = ident[4:]
        return (db, ident) if ident else None

    stem = _strip_structure_suffix(raw)
    if _PDB_ID_RE.match(stem):
        code = stem[4:] if stem.lower().startswith('pdb_') else stem
        return ('pdb', code)
    if _AF_ID_RE.match(stem):
        return ('alphafold', stem)
    if _UNIPROT_RE.match(stem):
        return ('alphafold', stem.upper())
    return None


class StructureInputDeclined(Exception):
    """The user declined to replace an input-structure entry by a loaded molecule or a fetched structure."""


def _is_existing_file(value: str, base_dir: Path | None) -> bool:
    """True when value names a file, as given or relative to base_dir (the folder the executable runs in)."""
    path = Path(value).expanduser()
    if path.is_file():
        return True
    return base_dir is not None and not path.is_absolute() and (Path(base_dir) / path).is_file()


def _download_alphafold_file(ident: str, dest_dir: Path, timeout_s: float = 30.0) -> Path:
    """Download an AlphaFold DB structure (.pdb or .cif) into dest_dir using the EBI API."""
    dest_dir.mkdir(parents=True, exist_ok=True)
    stem = _strip_structure_suffix(ident.strip())
    m = _AF_ID_RE.match(stem)
    url: str | None = None
    filename: str | None = None
    if m and m.group(4):
        acc, iso, frag, ver = m.group(1).upper(), m.group(2), m.group(3), m.group(4)
        base_id = f'{acc}-{iso}' if iso else acc
        filename = f'AF-{base_id}-F{frag}-model_v{ver}.cif'
        url = f'https://alphafold.ebi.ac.uk/files/{filename}'
    else:
        acc = _alphafold_accession(stem)
        if not acc:
            raise ValueError(f'Unrecognized AlphaFold ID: {ident!r}')
        api_url = f'https://alphafold.ebi.ac.uk/api/prediction/{acc.upper()}'
        with urllib.request.urlopen(api_url, timeout=timeout_s) as resp:
            payload = json.loads(resp.read().decode('utf-8'))
        entries = payload if isinstance(payload, list) else [payload]
        for entry in entries:
            if isinstance(entry, dict) and (entry.get('pdbUrl') or entry.get('cifUrl')):
                url = entry.get('pdbUrl') or entry.get('cifUrl')
                filename = Path(url.split('?', 1)[0]).name
                break
        if not url or not filename:
            raise RuntimeError(f'No AlphaFold DB entry found for {ident!r}.')

    target = dest_dir / filename
    with urllib.request.urlopen(url, timeout=timeout_s) as resp:
        data = resp.read()
    if not data:
        raise RuntimeError(f'Empty response while downloading AlphaFold structure {url}.')
    target.write_bytes(data)
    return target

# Writes molecule $molid to $outpath (current frame). With fmt "pdb", returns NEEDS_MMCIF without writing
# when a PDB file cannot hold the molecule: writepdb keeps only the first character of each chain ID,
# and a PDB atom serial number has 5 digits.
_TCL_WRITE_MOLECULE = (
    'apply {{molid outpath fmt} {'
    'set s [atomselect $molid all]; '
    'if {$fmt eq "pdb"} {'
    'set long 0; '
    'foreach c [lsort -unique [$s get chain]] {if {[string length $c] > 1} {set long 1; break}}; '
    'if {$long || [$s num] > 99999} {$s delete; return "NEEDS_MMCIF"}; '
    'set err [catch {$s writepdb $outpath} msg]'
    '} else {'
    'set f [molinfo $molid get frame]; '
    'set err [catch {animate write pdbx $outpath beg $f end $f sel $s $molid} msg]'
    '}; '
    '$s delete; '
    'if {$err} {error $msg}; '
    'return "OK"'
    '}}'
)


def _sanitize_stem(raw: str, fallback: str = 'model') -> str:
    """Turn a VMD molecule filename or name into a safe coordinate-file stem."""
    name = Path(raw).name if raw else ''
    low = name.lower()
    for suffix in _STRIP_SUFFIXES:
        if low.endswith(suffix):
            name = name[: -len(suffix)]
            break
    cleaned = re.sub(r'[^A-Za-z0-9._-]+', '_', name).strip('._-')
    return cleaned or fallback


def _format_structure_label(molid: str, name: str, filename: str) -> str:
    src = Path(filename).name if filename else ''
    prefix = f'#{molid}: ' if molid != '' else ''
    if src and src.lower() not in name.lower():
        return f'{prefix}{name} ({src})'
    return f'{prefix}{name}'


def _tcl_quote(value: str) -> str:
    """Escape a string for safe inclusion inside Tcl double quotes."""
    escaped = (
        value.replace('\\', '\\\\')
        .replace('"', '\\"')
        .replace('$', '\\$')
        .replace('[', '\\[')
        .replace(']', '\\]')
    )
    return f'"{escaped}"'


def _path_key(path) -> str:
    return os.path.realpath(str(path))


def _non_empty_file(path: Path) -> bool:
    return path.is_file() and path.stat().st_size > 0


def _remove(path: Path) -> None:
    if path.exists():
        try:
            path.unlink()
        except OSError:
            pass


class VMDService:
    def __init__(self, vmd_port: int = 5555):
        self.vmd_port = vmd_port
        self._staging_dir: Path | None = None
        # Staged file (real path) -> (molecule ID, molecule name, staging directory)
        self._staged_exports: dict[str, tuple[str, str, Path]] = {}

    def _get_staging_dir(self) -> Path:
        if self._staging_dir is None or not self._staging_dir.is_dir():
            self._staging_dir = Path(tempfile.mkdtemp(prefix='sbl_vmd_models_'))
        return self._staging_dir

    def eval_tcl(self, tcl_command: str, timeout_s: float = 1.0) -> str | None:
        """Evaluate a Tcl command in VMD via the SBL socket server.

        The VMD init file created by SBL starts a simple Tcl socket server
        (default port 5555) that evaluates one-line Tcl commands.

        Returns:
            A one-line response string (with newlines removed), or None if VMD
            is unreachable or returns an error.
        """
        cmd = (tcl_command or "").strip()
        if not cmd:
            return None

        try:
            with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as s:
                s.settimeout(timeout_s)
                s.connect(('localhost', self.vmd_port))
                s.sendall((cmd + "\n").encode())

                # Read a single-line response (best-effort).
                f = s.makefile('r', encoding='utf-8', errors='ignore', newline='\n')
                resp = f.readline()
        except Exception:
            return None

        if resp is None:
            return None
        resp = resp.strip()
        if not resp:
            return None
        if resp.startswith('SBL_ERROR:'):
            return None
        return resp

    def list_open_structures(self) -> list[dict]:
        """Return atomic molecules (numatoms > 0) currently loaded in VMD."""
        raw = self.eval_tcl(
            'apply {{} {'
            'set out {}; '
            'foreach m [molinfo list] {'
            'if {[molinfo $m get numatoms] > 0} {'
            # molinfo returns one list of files per keyword: keep the first file
            'set fn [lindex [lindex [molinfo $m get filename] 0] 0]; '
            'if {$fn eq "-"} {set fn ""} elseif {$fn ne ""} {'
            'set norm [file normalize $fn]; '
            'if {[file isfile $norm]} {set fn $norm}'
            '}; '
            'lappend out [format "%s\\x1f%s\\x1f%s" $m [molinfo $m get name] $fn]'
            '}}; '
            'return [join $out "\\x1e"]'
            '}}'
        )
        if not raw:
            return []

        structures: list[dict] = []
        for entry in raw.split('\x1e'):
            if not entry:
                continue
            parts = entry.split('\x1f')
            if len(parts) < 2:
                continue
            molid = parts[0].strip()
            name = parts[1].strip() or f'mol_{molid}'
            filename = parts[2].strip() if len(parts) > 2 else ''
            if filename in {'-', '""', "''"}:
                filename = ''
            structures.append({
                'id': molid,
                'name': name,
                'filename': filename,
                'label': _format_structure_label(molid, name, filename),
            })
        return structures

    def _write_molecule(self, molid: str, path: Path, fmt: str) -> str | None:
        return self.eval_tcl(f'{_TCL_WRITE_MOLECULE} {molid} {_tcl_quote(str(path))} {fmt}', timeout_s=30.0)

    def export_structure(self, structure: dict | str, staging_dir: Path | None = None) -> Path:
        """Export an open VMD molecule (current frame) to a staging .pdb file.

        When PDB cannot hold the molecule, or the PDB export fails, the molecule is staged as mmCIF:
        a copy of the mmCIF file it was read from, else the output of VMD's PDBx writer.
        """
        if isinstance(structure, str):
            target_id = structure.lstrip('#').strip()
            match = next((s for s in self.list_open_structures() if s['id'] == target_id), None)
            if match is None:
                raise ValueError(f'VMD molecule #{target_id} was not found.')
            structure = match

        molid = str(structure.get('id', '')).lstrip('#').strip()
        if not molid or not molid.isdigit():
            raise ValueError(f'Invalid VMD molecule ID: {molid!r}')

        filename = str(structure.get('filename') or '')
        name = str(structure.get('name') or f'mol_{molid}')
        stem = _sanitize_stem(filename or name, fallback=f'mol_{molid}')
        base_dir = Path(staging_dir) if staging_dir is not None else self._get_staging_dir()
        model_dir = base_dir / f'm_{molid}'
        model_dir.mkdir(parents=True, exist_ok=True)

        pdb_path = model_dir / f'{stem}.pdb'
        resp = self._write_molecule(molid, pdb_path, 'pdb')
        if resp == 'OK' and _non_empty_file(pdb_path):
            return self._record_export(pdb_path, molid, name, base_dir)
        _remove(pdb_path)
        reason = ('PDB cannot hold its chain IDs or atom count' if resp == 'NEEDS_MMCIF'
                  else 'VMD could not write a PDB file')

        cif_path = model_dir / f'{stem}.cif'
        # The mmCIF file the molecule was read from has all its records
        src = Path(filename) if filename else None
        if src is not None and src.is_file() and src.suffix.lower() in {'.cif', '.mmcif'}:
            shutil.copy2(src, cif_path)
            if _non_empty_file(cif_path):
                print(f'VMD #{molid}: {reason}; staged its mmCIF file instead: {cif_path}')
                return self._record_export(cif_path, molid, name, base_dir)
        if self._write_molecule(molid, cif_path, 'pdbx') == 'OK' and _non_empty_file(cif_path):
            print(f'VMD #{molid}: {reason}; exported mmCIF instead: {cif_path}')
            return self._record_export(cif_path, molid, name, base_dir)
        _remove(cif_path)
        raise RuntimeError(f'Failed to export VMD molecule #{molid} ({name}): {reason}, and no mmCIF could be written.')

    def _record_export(self, path: Path, molid: str, name: str, base_dir: Path) -> Path:
        self._staged_exports[_path_key(path)] = (molid, name, base_dir)
        return path

    def refresh_export(self, path: str) -> Path | None:
        """Export again the molecule a staged file came from, so that a run sees its current state.

        Returns None when the path is not a staged export or its molecule is no longer loaded (the
        file is kept). The molecule name is checked too, since a restarted VMD reuses molecule IDs.
        """
        entry = self._staged_exports.get(_path_key(path))
        if entry is None:
            return None
        molid, name, base_dir = entry
        match = next((s for s in self.list_open_structures() if s['id'] == molid and s['name'] == name), None)
        if match is None:
            return None
        return self.export_structure(match, staging_dir=base_dir)

    def find_open_structure(self, query: str) -> dict | None:
        """Match a user-entered molecule ID, name, filename, or PDB/AlphaFold ID to an open VMD molecule."""
        raw = (query or '').strip()
        if not raw:
            return None
        structures = self.list_open_structures()
        if not structures:
            return None

        if raw.startswith('#'):
            target_id = raw.lstrip('#').strip()
            return next((s for s in structures if s['id'] == target_id), None)

        low = raw.lower()
        for s in structures:
            fname = s.get('filename') or ''
            if s['name'].lower() == low or (fname and (fname.lower() == low or Path(fname).name.lower() == low)):
                return s

        if '/' in raw or '\\' in raw or raw[0] in '.~':
            return None

        parsed = parse_structure_id(raw)
        bare = parsed[1] if parsed is not None else raw
        query_stem = _strip_structure_suffix(bare).lower()
        query_af = _alphafold_accession(bare)

        for s in structures:
            fname = s.get('filename') or ''
            name_stem = _strip_structure_suffix(s['name']).lower()
            file_stem = _strip_structure_suffix(Path(fname).name).lower() if fname else ''
            if query_stem and (name_stem == query_stem or (file_stem and file_stem == query_stem)):
                return s
            if query_af and (name_stem.startswith(f'af-{query_af}-') or file_stem.startswith(f'af-{query_af}-')):
                return s
        return None

    def _hide_molecule(self, molid: str) -> None:
        """Hide an auto-fetched VMD molecule (toggle display off) without deleting it."""
        if molid and molid.isdigit():
            self.eval_tcl(f'mol off {molid}')

    def fetch_structure(self, spec: str, staging_dir: Path | None = None, *, hide: bool = True) -> tuple[dict, Path]:
        """Fetch a PDB or AlphaFold ID into VMD and export it to a staging file."""
        parsed = parse_structure_id(spec)
        if parsed is None:
            raise ValueError(f'Not a recognized structure ID: {spec!r}')
        db, ident = parsed
        base_dir = Path(staging_dir) if staging_dir is not None else self._get_staging_dir()

        if db in {'pdb', 'pdbe', 'pdbj'}:
            if len(ident) != 4:
                raise ValueError(f'VMD webpdb fetch supports 4-character PDB IDs; got {ident!r}.')
            molid = self.eval_tcl(f'{_TCL_FETCH_WEBPDB} {_tcl_quote(ident)}', timeout_s=60.0)
        elif db == 'alphafold':
            fetch_dir = base_dir / 'fetched'
            downloaded = _download_alphafold_file(ident, fetch_dir)
            molid = self.eval_tcl(f'{_TCL_LOAD_FILE} {_tcl_quote(str(downloaded))}', timeout_s=60.0)
        else:
            raise ValueError(f'VMD fetch supports PDB and AlphaFold IDs; unsupported database {db!r}.')

        if not molid or not molid.isdigit():
            raise RuntimeError(
                f'VMD could not fetch "{db}:{ident}" (check that VMD is running on port {self.vmd_port}).'
            )

        match = next((s for s in self.list_open_structures() if s['id'] == molid), None)
        if match is None:
            raise RuntimeError(f'VMD molecule #{molid} loaded for "{db}:{ident}" was not found.')
        exported = self.export_structure(match, staging_dir=base_dir)
        if hide:
            self._hide_molecule(molid)
        return match, exported

    def resolve_structure_input(
        self,
        value: str,
        *,
        allow_fetch: bool = True,
        hide_fetched: bool = True,
        staging_dir: Path | None = None,
        base_dir: Path | None = None,
        confirm=None,
    ) -> Path | None:
        """Resolve an input-structure entry: refresh staged export, match open molecule, or fetch by ID.

        A value naming a file, as given or relative to base_dir (the folder the executable runs in),
        is left as is. Before replacing a value that is not a file by a loaded molecule or a fetched
        structure, confirm(value, replacement) is asked when given: a False answer raises
        StructureInputDeclined. Returns a staged Path, or None when the value is left as is.
        """
        raw = (value or '').strip()
        if not raw:
            return None
        refreshed = self.refresh_export(raw)
        if refreshed is not None:
            return refreshed
        if _is_existing_file(raw, base_dir):
            return None
        matched = self.find_open_structure(raw)
        if matched is not None:
            if confirm is not None and not confirm(raw, f"the loaded molecule {matched['label']}"):
                raise StructureInputDeclined(raw)
            return self.export_structure(matched, staging_dir=staging_dir)
        parsed = parse_structure_id(raw) if allow_fetch else None
        if parsed is not None:
            if confirm is not None and not confirm(raw, f'{parsed[0]}:{parsed[1]}, fetched by VMD'):
                raise StructureInputDeclined(raw)
            _, exported = self.fetch_structure(raw, staging_dir=staging_dir, hide=hide_fetched)
            return exported
        return None

    def get_top_molecule_filename(self) -> str | None:
        """Return the absolute path of the top molecule's first file, if any."""
        # Resolve the path in VMD, where relative molecule filenames are valid.
        # molinfo returns one list of files per keyword: keep the first file.
        value = self.eval_tcl(
            'apply {{filename} {'
            'if {$filename eq "" || $filename eq "-"} {return ""}; '
            'return [file normalize $filename]'
            '}} [lindex [lindex [molinfo top get filename] 0] 0]'
        )
        if not value:
            return None
        # VMD may return "" or "-" for molecules without an on-disk filename.
        if value in {'-', '""', "''"}:
            return None
        return value

    def load_file_to_viewer(self, file_path: str) -> None:
        """Load a PDB/CIF file into VMD or display other files in a text viewer."""
        if not file_path or not os.path.exists(file_path):
            messagebox.showwarning('File Not Found', f'The file was not found:\n{file_path}')
            return

        ext = os.path.splitext(file_path)[1].lower()
        if ext in ['.pdb', '.cif', '.mmcif']:
            try:
                with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as s:
                    s.connect(('localhost', self.vmd_port))
                    command = f'mol new \"{file_path}\"\n'
                    s.send(command.encode())
                    print(f'Load command sent to VMD for file: {file_path}')
            except Exception as e:
                messagebox.showwarning('VMD Connection Warning', f'Could not send load command to VMD.\nError: {e}')
        else:
            # Display content in a new window for other file types
            self._display_file_content(file_path)

    def _display_file_content(self, file_path: str) -> None:
        """Display file content in a new window."""
        try:
            content = Path(file_path).read_text(encoding='utf-8', errors='ignore')
            viewer = tk.Toplevel()
            viewer.title(os.path.basename(file_path))
            viewer.geometry('800x600')
            text_widget = tk.Text(viewer, wrap='word', state='normal')
            text_widget.insert('1.0', content)
            text_widget.configure(state='disabled')
            scrollbar = tk.Scrollbar(viewer, orient='vertical', command=text_widget.yview)
            text_widget.configure(yscrollcommand=scrollbar.set)
            scrollbar.pack(side='right', fill='y')
            text_widget.pack(side='left', fill='both', expand=True)
        except Exception as e:
            messagebox.showwarning('File Read Error', f'Failed to read or display file:\n{e}')

    def visualize(self, post_dir: str | Path) -> None:
        """Send a visualization command to VMD via socket."""
        if not post_dir:
            print('Missing post output directory; cannot visualize in VMD.')
            return

        post_dir = Path(post_dir)
        if not any(post_dir.glob('*.vmd')):
            print(f'No VMD visualization files found in: {post_dir}')
            return
        
        try:
            with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as s:
                s.connect(('localhost', self.vmd_port))
                command = f'vmd_visualize_sbl_plugin "{post_dir}"\n'
                s.send(command.encode())
                print(f'Visualization command sent to VMD with post directory: {post_dir}')
        except Exception as e:
            print(f'Could not connect to VMD socket: {e}')
            messagebox.showwarning('VMD Connection Warning', 
                                 f'Could not connect to VMD on port {self.vmd_port}.\nError: {e}')
