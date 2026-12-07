"""ChimeraX integration service: shows run results in the ChimeraX session."""

from __future__ import annotations
import os
import re
import tempfile
from pathlib import Path

from Qt import QtWidgets

QMessageBox = QtWidgets.QMessageBox
QDialog = QtWidgets.QDialog
QVBoxLayout = QtWidgets.QVBoxLayout
QTextEdit = QtWidgets.QTextEdit

STRUCTURE_SUFFIXES = {'.pdb', '.cif', '.mmcif', '.ent', '.pqr', '.mol2', '.sdf'}
SCRIPT_SUFFIXES = {'.cxc', '.bild'}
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


def _normalize_alphafold_id(ident: str) -> str:
    """Normalize an AlphaFold filename/ID into a form accepted by ChimeraX's alphafold fetcher."""
    stem = _strip_structure_suffix(ident.strip())
    m = _AF_ID_RE.match(stem)
    if not m:
        return stem
    acc, iso, frag, ver = m.groups()
    acc = acc.upper()
    if ver:
        return f'AF-{acc}-{iso}-F{frag}-v{ver}' if iso else f'AF-{acc}-F{frag}-v{ver}'
    return f'{acc}-{iso}' if iso else acc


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
        if db in {'pdb', 'pdbe', 'pdbj', 'pdb_redo', 'redo'}:
            ident = _strip_structure_suffix(ident)
            if ident.lower().startswith('pdb_') and len(ident) == 12:
                ident = ident[4:]
        elif db == 'alphafold':
            ident = _normalize_alphafold_id(ident)
        return (db, ident) if ident else None

    stem = _strip_structure_suffix(raw)
    if _PDB_ID_RE.match(stem):
        code = stem[4:] if stem.lower().startswith('pdb_') else stem
        return ('pdb', code)
    if _AF_ID_RE.match(stem):
        return ('alphafold', _normalize_alphafold_id(stem))
    if _UNIPROT_RE.match(stem):
        return ('alphafold', stem.upper())
    return None


class StructureInputDeclined(Exception):
    """The user declined to replace an input-structure entry by an open model or a fetched structure."""


def _is_existing_file(value: str, base_dir: Path | None) -> bool:
    """True when value names a file, as given or relative to base_dir (the folder the executable runs in)."""
    path = Path(value).expanduser()
    if path.is_file():
        return True
    return base_dir is not None and not path.is_absolute() and (Path(base_dir) / path).is_file()


def _pdb_loses_data(chain_ids, num_atoms: int) -> bool:
    """True when a PDB file cannot hold the structure: multi-character chain IDs or too many atoms.

    The PDB writers of the viewers do not fail in that case: they truncate or shift the chain IDs.
    """
    if num_atoms > _PDB_MAX_ATOMS:
        return True
    return any(len(str(c)) > 1 for c in chain_ids)


def _path_key(path) -> str:
    return os.path.realpath(str(path))


def _sanitize_stem(raw: str, fallback: str = 'model') -> str:
    """Turn a model filename or name into a safe coordinate-file stem."""
    name = Path(raw).name if raw else ''
    low = name.lower()
    for suffix in _STRIP_SUFFIXES:
        if low.endswith(suffix):
            name = name[: -len(suffix)]
            break
    cleaned = re.sub(r'[^A-Za-z0-9._-]+', '_', name).strip('._-')
    return cleaned or fallback


def _format_structure_label(id_string: str, name: str, filename: str) -> str:
    src = Path(filename).name if filename else ''
    prefix = f'#{id_string}: ' if id_string else ''
    if src and src.lower() not in name.lower():
        return f'{prefix}{name} ({src})'
    return f'{prefix}{name}'


class ChimeraXService:
    """Opens structures and SBL ChimeraX scripts through the ChimeraX command line."""

    def __init__(self, session):
        self.session = session
        self._models = []  # models opened by the last visualization
        self._staging_dir: Path | None = None
        # Staged file (real path) -> (source model, staging directory) of the exports of open models
        self._staged_exports: dict[str, tuple] = {}

    def _run(self, command: str):
        from chimerax.core.commands import run
        return run(self.session, command, log=True)

    def _get_staging_dir(self) -> Path:
        if self._staging_dir is None or not self._staging_dir.is_dir():
            self._staging_dir = Path(tempfile.mkdtemp(prefix='sbl_chimerax_models_'))
        return self._staging_dir

    def list_open_structures(self) -> list[dict]:
        """Return atomic structures currently open in the ChimeraX session."""
        if self.session is None or not hasattr(self.session, 'models'):
            return []
        try:
            from chimerax.atomic import AtomicStructure
            models = list(self.session.models.list(type=AtomicStructure))
        except ImportError:
            models = [
                m for m in self.session.models.list()
                if getattr(m, 'is_atomic_structure', hasattr(m, 'atoms'))
            ]
        except Exception:
            return []

        structures: list[dict] = []
        for m in models:
            if getattr(m, 'deleted', False):
                continue
            id_string = str(getattr(m, 'id_string', '') or '')
            name = str(getattr(m, 'name', '') or (f'model_{id_string}' if id_string else 'model'))
            filename = str(getattr(m, 'filename', None) or '')
            structures.append({
                'id': id_string,
                'name': name,
                'filename': filename,
                'label': _format_structure_label(id_string, name, filename),
                'model': m,
            })
        return structures

    def _save_model(self, id_string: str, target_path: Path, fmt: str) -> None:
        escaped = str(target_path).replace('"', '\\"')
        self._run(f'save "{escaped}" models #{id_string} format {fmt}')

    @staticmethod
    def _needs_mmcif(model) -> bool:
        """True when saving the model as PDB would truncate its chain IDs or atom serial numbers."""
        if model is None:
            return False
        try:
            num_atoms = int(getattr(model, 'num_atoms', 0) or 0)
            residues = getattr(model, 'residues', None)
            chain_ids = set(residues.chain_ids) if residues is not None else set()
        except Exception:
            return False
        return _pdb_loses_data(chain_ids, num_atoms)

    def export_structure(self, structure: dict | str, staging_dir: Path | None = None) -> Path:
        """Export an open ChimeraX atomic structure to a staging .pdb file.

        The structure is saved as mmCIF when PDB cannot hold it, or when the PDB export fails.
        """
        if isinstance(structure, str):
            target_id = structure.lstrip('#').strip()
            match = next((s for s in self.list_open_structures() if s['id'] == target_id), None)
            if match is None:
                raise ValueError(f'ChimeraX structure #{target_id} was not found.')
            structure = match

        id_string = str(structure.get('id', '')).lstrip('#').strip()
        if not id_string:
            raise ValueError('Cannot export a ChimeraX structure without a model ID.')

        safe_id = re.sub(r'[^A-Za-z0-9_-]+', '_', id_string).strip('_') or 'model'
        stem = _sanitize_stem(structure.get('filename') or structure.get('name') or '', fallback=f'model_{safe_id}')
        base_dir = Path(staging_dir) if staging_dir is not None else self._get_staging_dir()
        model_dir = base_dir / f'm_{safe_id}'
        model_dir.mkdir(parents=True, exist_ok=True)

        model = structure.get('model')
        formats = [('cif', 'mmcif')] if self._needs_mmcif(model) else [('pdb', 'pdb'), ('cif', 'mmcif')]
        errors: list[str] = []
        for suffix, fmt in formats:
            path = model_dir / f'{stem}.{suffix}'
            try:
                self._save_model(id_string, path, fmt)
                if path.is_file() and path.stat().st_size > 0:
                    if errors:
                        print(f'PDB export failed for #{id_string} ({errors[0]}); exported mmCIF instead: {path}')
                    self._staged_exports[_path_key(path)] = (model, base_dir)
                    return path
                errors.append(f'{fmt}: ChimeraX did not produce a non-empty file')
            except Exception as exc:
                errors.append(f'{fmt}: {exc}')
            if path.exists():
                try:
                    path.unlink()
                except OSError:
                    pass
        raise RuntimeError(f'Failed to export ChimeraX model #{id_string} ({"; ".join(errors)}).')

    def _open_source_model(self, path: str):
        """The open model that a staged file was exported from (None: not an export, or model closed)."""
        model, _ = self._staged_exports.get(_path_key(path), (None, None))
        if model is None or getattr(model, 'deleted', False):
            return None
        return model

    def refresh_export(self, path: str) -> Path | None:
        """Export again the open model a staged file came from, so that a run sees its current state.

        Returns None when the path is not a staged export or its model was closed (the file is kept).
        """
        model = self._open_source_model(path)
        if model is None:
            return None
        match = next((s for s in self.list_open_structures() if s['model'] is model), None)
        if match is None:
            return None
        _, base_dir = self._staged_exports[_path_key(path)]
        return self.export_structure(match, staging_dir=base_dir)

    def find_open_structure(self, query: str) -> dict | None:
        """Match a user-entered model ID, name, filename, or PDB/AlphaFold ID to an open structure."""
        raw = (query or '').strip()
        if not raw:
            return None
        structures = self.list_open_structures()
        if not structures:
            return None

        # Explicit model spec (#1, #1.1)
        if raw.startswith('#'):
            target_id = raw.lstrip('#').strip()
            return next((s for s in structures if s['id'] == target_id), None)

        low = raw.lower()
        # Exact match on model name, full filename, or basename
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
            if query_af:
                if s['name'].lower() == f'alphafold {query_af}' or file_stem.startswith(f'af-{query_af}-'):
                    return s
        return None

    def _hide_models(self, structures: list[dict]) -> None:
        """Hide auto-fetched models in the ChimeraX viewport without closing them."""
        for s in structures:
            id_string = str(s.get('id', '')).lstrip('#').strip()
            if not id_string:
                continue
            try:
                self._run(f'hide #{id_string} models')
            except Exception:
                model = s.get('model')
                if model is not None and hasattr(model, 'display'):
                    try:
                        model.display = False
                    except Exception:
                        pass

    def fetch_structure(self, spec: str, staging_dir: Path | None = None, *, hide: bool = True) -> tuple[dict, Path]:
        """Fetch a structure ID via ChimeraX's open command and export it to a staging file."""
        parsed = parse_structure_id(spec)
        if parsed is None:
            raise ValueError(f'Not a recognized structure ID: {spec!r}')
        db, ident = parsed
        before_models = {id(s['model']) for s in self.list_open_structures()}
        self._run(f'open {db}:{ident}')
        after = self.list_open_structures()
        added = [s for s in after if id(s['model']) not in before_models]
        if not added:
            raise RuntimeError(f'ChimeraX did not open an atomic structure for "{db}:{ident}".')
        chosen = added[0]
        exported = self.export_structure(chosen, staging_dir=staging_dir)
        if hide:
            self._hide_models(added)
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
        """Resolve an input-structure entry: refresh staged export, match open model, or fetch by ID.

        A value naming a file, as given or relative to base_dir (the folder the executable runs in),
        is left as is. Before replacing a value that is not a file by an open model or a fetched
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
            if confirm is not None and not confirm(raw, f"the open model {matched['label']}"):
                raise StructureInputDeclined(raw)
            return self.export_structure(matched, staging_dir=staging_dir)
        parsed = parse_structure_id(raw) if allow_fetch else None
        if parsed is not None:
            if confirm is not None and not confirm(raw, f'{parsed[0]}:{parsed[1]}, fetched by ChimeraX'):
                raise StructureInputDeclined(raw)
            _, exported = self.fetch_structure(raw, staging_dir=staging_dir, hide=hide_fetched)
            return exported
        return None

    def _open(self, path: Path):
        models = self._run(f'open "{path}"') or []
        self._models.extend(m for m in models if hasattr(m, 'id'))
        return models

    def load_file_to_viewer(self, file_path: str) -> None:
        """Open a structure in ChimeraX, or show any other file in a text viewer."""
        if not file_path or not os.path.exists(file_path):
            QMessageBox.warning(None, 'File Not Found', f'The file was not found:\n{file_path}')
            return
        ext = os.path.splitext(file_path)[1].lower()
        if ext in STRUCTURE_SUFFIXES or ext in SCRIPT_SUFFIXES:
            try:
                self._open(Path(file_path))
            except Exception as e:
                QMessageBox.warning(None, 'ChimeraX Open Error', f'Failed to open:\n{e}')
        else:
            self._display_file_content(file_path)

    def _display_file_content(self, file_path: str) -> None:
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

    @staticmethod
    def chimerax_scripts(directory: Path | None) -> list[Path]:
        """SBL ChimeraX outputs of a directory: *chimerax*.py scripts, .cxc and .bild files."""
        if directory is None or not Path(directory).is_dir():
            return []
        files = []
        for f in sorted(Path(directory).iterdir()):
            if not f.is_file():
                continue
            if (f.suffix == '.py' and 'chimerax' in f.name.lower()) or f.suffix.lower() in SCRIPT_SUFFIXES:
                files.append(f)
        return files

    def visualize(self, post_dir: Path | None = None, output_dir: Path | None = None, input_file: str = '') -> None:
        """Replace the models of the previous run by the ChimeraX outputs of this run.

        As for the PyMOL plugin, the ChimeraX scripts of the post-analysis (post/1_chimerax.py)
        own the visualization: they open the structures and the executable outputs themselves.
        Without them, the input structure and the ChimeraX outputs of the executable are opened.
        """
        alive = [m for m in self._models if not m.deleted]
        if alive:
            self.session.models.close(alive)
        self._models = []

        post_scripts = self.chimerax_scripts(post_dir)
        before = set(self.session.models.list())
        if post_scripts:
            scripts = post_scripts
        else:
            # A visible open model (From ChimeraX) is already shown; skip its staged copy unless hidden
            src_model = self._open_source_model(input_file) if input_file else None
            if (input_file and Path(input_file).suffix.lower() in STRUCTURE_SUFFIXES and Path(input_file).is_file()
                    and (src_model is None or not getattr(src_model, 'display', True))):
                self._open(Path(input_file).resolve())
            scripts = self.chimerax_scripts(output_dir)
        for script in scripts:
            try:
                self._run(f'open "{script}"')
                print(f'Opened ChimeraX output: {script.name}')
            except Exception as e:
                print(f'[ChimeraX script error] {script.name}: {e}')
                QMessageBox.warning(None, 'ChimeraX Script Warning', f'Failed to open {script.name}:\n{e}')
        self._models.extend(m for m in self.session.models.list() if m not in before)
        try:
            self._run('view')
        except Exception:
            pass
