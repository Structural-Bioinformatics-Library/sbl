"""PyMOL integration service."""

from __future__ import annotations
import json
import os
import re
import tempfile
import urllib.request
from pathlib import Path
from pymol.Qt import QtWidgets

QMessageBox = QtWidgets.QMessageBox
QDialog = QtWidgets.QDialog
QVBoxLayout = QtWidgets.QVBoxLayout
QTextEdit = QtWidgets.QTextEdit

try:
    import pymol.cmd
    PYMOL_AVAILABLE = True
except ImportError:
    pymol = None
    PYMOL_AVAILABLE = False

_STRIP_SUFFIXES = ('.pdb.gz', '.cif.gz', '.mmcif.gz', '.bcif.gz', '.ent.gz',
                   '.pdb', '.cif', '.mmcif', '.bcif', '.ent', '.pqr', '.mol2', '.sdf')
# A PDB record holds a 1-character chain ID and a 5-digit atom serial number.
_PDB_MAX_ATOMS = 99999

_PDB_ID_RE = re.compile(r'^(?:[0-9][A-Za-z0-9]{3}|[0-9]{5}[A-Za-z0-9]{3}|pdb_[0-9]{4}[0-9][A-Za-z0-9]{3})$', re.IGNORECASE)
_AF_ID_RE = re.compile(r'^AF-([A-Za-z0-9]+)(?:-(\d+))?-F(\d+)(?:-(?:model_)?v(\d+))?$', re.IGNORECASE)
_UNIPROT_RE = re.compile(r'^(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})(?:-\d+)?$', re.IGNORECASE)
_DB_PREFIX_RE = re.compile(r'^([A-Za-z][A-Za-z0-9_+-]{1,}):([^\s/\\]+)$')
_URL_SCHEMES = {'http', 'https', 'ftp', 'file'}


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
    """The user declined to replace an input-structure entry by a loaded object or a fetched structure."""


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


def _pdb_loses_data(chain_ids, num_atoms: int) -> bool:
    """True when a PDB file cannot hold the structure: multi-character chain IDs or too many atoms.

    PyMOL does not fail in that case: it writes the first character of each chain ID.
    """
    if num_atoms > _PDB_MAX_ATOMS:
        return True
    return any(len(str(c)) > 1 for c in chain_ids)


def _path_key(path) -> str:
    return os.path.realpath(str(path))


def _sanitize_stem(raw: str, fallback: str = 'model') -> str:
    """Turn a PyMOL object name into a safe coordinate-file stem."""
    name = Path(raw).name if raw else ''
    low = name.lower()
    for suffix in _STRIP_SUFFIXES:
        if low.endswith(suffix):
            name = name[: -len(suffix)]
            break
    cleaned = re.sub(r'[^A-Za-z0-9._-]+', '_', name).strip('._-')
    return cleaned or fallback


class PyMolService:
    def __init__(self):
        self.available = PYMOL_AVAILABLE
        self._plugin_objects: set[str] = set()
        self._staging_dir: Path | None = None
        # Staged file (real path) -> (source object name, staging directory)
        self._staged_exports: dict[str, tuple[str, Path]] = {}

    def _cmd(self):
        if not self.available or pymol is None or not hasattr(pymol, 'cmd'):
            return None
        return pymol.cmd

    def _get_staging_dir(self) -> Path:
        if self._staging_dir is None or not self._staging_dir.is_dir():
            self._staging_dir = Path(tempfile.mkdtemp(prefix='sbl_pymol_models_'))
        return self._staging_dir

    def _all_object_names(self) -> list[str]:
        cmd = self._cmd()
        if cmd is None:
            return []
        try:
            if hasattr(cmd, 'get_names'):
                return list(cmd.get_names('objects') or [])
            if hasattr(cmd, 'get_object_list'):
                return list(cmd.get_object_list('(all)') or [])
        except Exception:
            pass
        return []

    def list_open_structures(self) -> list[dict]:
        """Return molecular structure objects currently loaded in PyMOL."""
        cmd = self._cmd()
        if cmd is None:
            return []
        try:
            if hasattr(cmd, 'get_object_list'):
                names = list(cmd.get_object_list('(all)') or [])
            else:
                names = self._all_object_names()
        except Exception:
            return []

        structures: list[dict] = []
        for name in names:
            if hasattr(cmd, 'get_type'):
                try:
                    obj_type = cmd.get_type(name)
                    if obj_type and obj_type != 'object:molecule':
                        continue
                except Exception:
                    pass
            structures.append({
                'id': name,
                'name': name,
                'filename': '',
                'label': name,
            })
        return structures

    def _needs_mmcif(self, obj_name: str) -> bool:
        """True when saving the object as PDB would truncate its chain IDs or atom serial numbers."""
        cmd = self._cmd()
        try:
            chain_ids = cmd.get_chains(obj_name) if hasattr(cmd, 'get_chains') else []
            num_atoms = cmd.count_atoms(obj_name) if hasattr(cmd, 'count_atoms') else 0
        except Exception:
            return False
        return _pdb_loses_data(chain_ids or [], int(num_atoms or 0))

    def _staged_stem(self, obj_name: str) -> str:
        """Stem of the staged file of an object, distinct from the names of the user's objects.

        PyMOL names a loaded file after its stem: a script loading the staged file under the name of an
        existing object would add a state to that object instead of creating a new one.
        """
        base = _sanitize_stem(obj_name, fallback='model') + '_input'
        taken = {n.lower() for n in self._all_object_names() if n not in self._plugin_objects}
        stem, index = base, 2
        while stem.lower() in taken:
            stem, index = f'{base}{index}', index + 1
        return stem

    def export_structure(self, structure: dict | str, staging_dir: Path | None = None) -> Path:
        """Export a PyMOL molecular object to a staging .pdb file.

        The object is saved as mmCIF when PDB cannot hold it, or when the PDB export fails.
        """
        cmd = self._cmd()
        if cmd is None:
            raise RuntimeError('PyMOL is not available.')

        obj_name = structure['id'] if isinstance(structure, dict) else str(structure)
        obj_name = obj_name.strip()
        if not obj_name:
            raise ValueError('Cannot export a PyMOL structure without an object name.')

        base_dir = Path(staging_dir) if staging_dir is not None else self._get_staging_dir()
        model_dir = base_dir / f'm_{_sanitize_stem(obj_name, fallback="model")}'
        model_dir.mkdir(parents=True, exist_ok=True)
        stem = self._staged_stem(obj_name)

        suffixes = ['.cif'] if self._needs_mmcif(obj_name) else ['.pdb', '.cif']
        errors: list[str] = []
        for suffix in suffixes:
            path = model_dir / f'{stem}{suffix}'
            try:
                cmd.save(str(path), obj_name)  # the format follows the extension
                if path.is_file() and path.stat().st_size > 0:
                    if errors:
                        print(f'PDB export failed for {obj_name} ({errors[0]}); exported mmCIF instead: {path}')
                    self._staged_exports[_path_key(path)] = (obj_name, base_dir)
                    return path
                errors.append(f'{suffix}: PyMOL did not produce a non-empty file')
            except Exception as exc:
                errors.append(f'{suffix}: {exc}')
            if path.exists():
                try:
                    path.unlink()
                except OSError:
                    pass
        raise RuntimeError(f'Failed to export PyMOL object {obj_name} ({"; ".join(errors)}).')

    def refresh_export(self, path: str) -> Path | None:
        """Export again the object a staged file came from, so that a run sees its current state.

        Returns None when the path is not a staged export or its object was deleted (the file is kept).
        """
        entry = self._staged_exports.get(_path_key(path))
        if entry is None:
            return None
        obj_name, base_dir = entry
        if obj_name not in {s['id'] for s in self.list_open_structures()}:
            return None
        return self.export_structure(obj_name, staging_dir=base_dir)

    def find_open_structure(self, query: str) -> dict | None:
        """Match a user-entered object name, filename, or PDB/AlphaFold ID to a loaded PyMOL object."""
        raw = (query or '').strip()
        if not raw:
            return None
        structures = self.list_open_structures()
        if not structures:
            return None

        low = raw.lower()
        for s in structures:
            if s['id'].lower() == low or s['name'].lower() == low:
                return s

        if '/' in raw or '\\' in raw or raw[0] in '.~#':
            return None

        parsed = parse_structure_id(raw)
        bare = parsed[1] if parsed is not None else raw
        query_stem = _strip_structure_suffix(bare).lower()
        query_af = _alphafold_accession(bare)

        for s in structures:
            obj_stem = _strip_structure_suffix(s['name']).lower()
            if query_stem and obj_stem == query_stem:
                return s
            if query_af and (obj_stem == query_af or obj_stem.startswith(f'af-{query_af}-')):
                return s
        return None

    def _hide_objects(self, structures: list[dict]) -> None:
        """Hide auto-fetched molecular objects in PyMOL without deleting them."""
        cmd = self._cmd()
        if cmd is None:
            return
        for s in structures:
            obj_name = s.get('id')
            if not obj_name:
                continue
            try:
                if hasattr(cmd, 'disable'):
                    cmd.disable(obj_name)
                elif hasattr(cmd, 'hide'):
                    cmd.hide('everything', obj_name)
            except Exception:
                pass

    def fetch_structure(self, spec: str, staging_dir: Path | None = None, *, hide: bool = True) -> tuple[dict, Path]:
        """Fetch a PDB or AlphaFold ID into PyMOL and export it to a staging file."""
        cmd = self._cmd()
        if cmd is None:
            raise RuntimeError('PyMOL is not available to fetch structures.')
        parsed = parse_structure_id(spec)
        if parsed is None:
            raise ValueError(f'Not a recognized structure ID: {spec!r}')
        db, ident = parsed
        base_dir = Path(staging_dir) if staging_dir is not None else self._get_staging_dir()
        fetch_dir = base_dir / 'fetched'
        fetch_dir.mkdir(parents=True, exist_ok=True)

        before = {s['id'] for s in self.list_open_structures()}
        if db in {'pdb', 'pdbe', 'pdbj'}:
            if not hasattr(cmd, 'fetch'):
                raise RuntimeError('PyMOL cmd.fetch is not available.')
            try:
                cmd.fetch(ident, async_=0, path=str(fetch_dir))
            except TypeError:
                try:
                    cmd.fetch(ident, async_=0)
                except TypeError:
                    cmd.fetch(ident)
        elif db == 'alphafold':
            downloaded = _download_alphafold_file(ident, fetch_dir)
            obj_name = _sanitize_stem(downloaded.name, fallback='alphafold_model')
            cmd.load(str(downloaded), obj_name)
        else:
            raise ValueError(f'PyMOL fetch supports PDB and AlphaFold IDs; unsupported database {db!r}.')

        after = self.list_open_structures()
        added = [s for s in after if s['id'] not in before]
        chosen = added[0] if added else self.find_open_structure(spec)
        if chosen is None:
            raise RuntimeError(f'PyMOL did not load a molecular object for "{db}:{ident}".')
        exported = self.export_structure(chosen, staging_dir=base_dir)
        if hide:
            self._hide_objects(added or [chosen])
        if hasattr(cmd, 'refresh'):
            try:
                cmd.refresh()
            except Exception:
                pass
        return chosen, exported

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
        """Resolve an input-structure entry: refresh staged export, match loaded object, or fetch by ID.

        A value naming a file, as given or relative to base_dir (the folder the executable runs in),
        is left as is. Before replacing a value that is not a file by a loaded object or a fetched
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
            if confirm is not None and not confirm(raw, f"the loaded object {matched['label']}"):
                raise StructureInputDeclined(raw)
            return self.export_structure(matched, staging_dir=staging_dir)
        parsed = parse_structure_id(raw) if allow_fetch else None
        if parsed is not None:
            if confirm is not None and not confirm(raw, f'{parsed[0]}:{parsed[1]}, fetched by PyMOL'):
                raise StructureInputDeclined(raw)
            _, exported = self.fetch_structure(raw, staging_dir=staging_dir, hide=hide_fetched)
            return exported
        return None

    def load_file_to_viewer(self, file_path: str) -> None:
        """Load a PDB/CIF file into PyMOL or display other files in a text viewer."""
        if not file_path or not os.path.exists(file_path):
            QMessageBox.warning(None, 'File Not Found', f'The file was not found:\n{file_path}')
            return

        ext = os.path.splitext(file_path)[1].lower()
        if ext in ['.pdb', '.cif', '.mmcif']:
            cmd = self._cmd()
            if cmd is not None:
                try:
                    cmd.load(file_path)
                    cmd.refresh()
                    print(f'Loaded structure {file_path} into PyMOL.')
                except Exception as e:
                    QMessageBox.warning(None, 'PyMOL Load Error', f'Failed to load structure:\n{e}')
            else:
                QMessageBox.information(None, 'PyMOL Not Available', 'PyMOL is not available for visualization.')
        else:
            # Display content in a new window for other file types
            self._display_file_content(file_path)

    def _display_file_content(self, file_path: str) -> None:
        """Display file content in a new window."""
        try:
            content = Path(file_path).read_text(encoding='utf-8', errors='ignore')
            viewer = QDialog()
            viewer.setWindowTitle(os.path.basename(file_path))
            viewer.resize(800, 600)
            layout = QVBoxLayout(viewer)
            text_edit = QTextEdit()
            text_edit.setPlainText(content)
            text_edit.setReadOnly(True)
            layout.addWidget(text_edit)
            viewer.exec()
        except Exception as e:
            QMessageBox.warning(None, 'File Read Error', f'Failed to read or display file:\n{e}')

    def visualize(self, post_dir: str | Path) -> None:
        """Replace the objects of the previous run by the PyMOL outputs of this run."""
        cmd = self._cmd()
        if cmd is None:
            print('PyMOL not available for visualization')
            return
        
        post_path = Path(post_dir) if isinstance(post_dir, str) else post_dir
        
        if not post_path.exists():
            print(f'Missing post output directory; cannot visualize in PyMOL: {post_path}')
            return
        
        try:
            print('Loading visualization files in PyMOL...')
            
            # Clear only objects created by the previous plugin run, keeping user models intact
            existing = set(self._all_object_names())
            for obj in sorted(self._plugin_objects):
                if obj in existing:
                    try:
                        cmd.delete(obj)
                    except Exception as e:
                        print(f'Warning: Failed to delete previous PyMOL object {obj}: {e}')
            self._plugin_objects.clear()

            before = set(self._all_object_names())
            
            # Load all .py files (PyMOL scripts) in sorted order
            py_files = sorted([f for f in post_path.iterdir() if f.suffix == '.py'])
            for py_file in py_files:
                try:
                    if hasattr(cmd, 'run'):
                        cmd.run(str(py_file))
                    else:
                        cmd.do(f'run {py_file}')
                    print(f'Executed PyMOL script: {py_file.name}')
                except Exception as e:
                    print(f'[PyMOL script error] {py_file.name}: {e}')
                    QMessageBox.warning(None, 'PyMOL Script Warning', f'Failed to execute {py_file.name}:\n{str(e)}')

            after = set(self._all_object_names())
            self._plugin_objects.update(after - before)
            
            cmd.refresh()
            print('PyMOL visualization completed')
            
        except Exception as e:
            print(f'Error in PyMOL visualization: {e}')
            QMessageBox.warning(None, 'PyMOL Visualization Warning', f'PyMOL visualization failed:\n{str(e)}')
