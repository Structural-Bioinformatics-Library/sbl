from __future__ import annotations
from pathlib import Path
import json

from .file_service import FileService

class ViewerService:
    def __init__(self, files: FileService) -> None:
        self.files = files

    def stage_post_outputs(self, post_dir: Path, viewer_dir: Path) -> list[str]:
        """Copy JSON (and referenced PDBs) into viewer_dir. Returns copied JSON filenames."""
        copied: list[str] = []
        if not post_dir.exists():
            return copied
        json_files = sorted([p for p in post_dir.iterdir() if p.suffix == '.json'])
        for src_json in json_files:
            try:
                data = json.loads(src_json.read_text(encoding='utf-8'))
                # Copy referenced structures if present (NGL-style); geometry viewers usually self-contained.
                for entry in (data.get('structures') or []):
                    self._copy_structure_entry(entry, post_dir, viewer_dir)
                # Copy the JSON itself with cache-bump
                dst = viewer_dir / src_json.name
                self.files.copy_with_bump(src_json, dst)
                copied.append(src_json.name)
            except Exception:
                # best-effort staging; continue
                pass
        return copied

    def _copy_structure_entry(self, entry, post_dir: Path, viewer_dir: Path) -> None:
        if isinstance(entry, str):
            self._copy_candidate(entry, post_dir, viewer_dir)
        elif isinstance(entry, dict):
            for key in ('file', 'path', 'src', 'pdb'):
                if key in entry and isinstance(entry[key], str):
                    self._copy_candidate(entry[key], post_dir, viewer_dir)

    def _copy_candidate(self, cand: str, post_dir: Path, viewer_dir: Path) -> None:
        p = Path(cand)
        if not p.is_absolute():
            p1 = post_dir / p
            if p1.exists():
                p = p1
            else:
                # if the json is in a nested folder, post_dir covers it
                p = (post_dir / cand)
        if p.exists():
            self.files.copy_with_bump(p, viewer_dir / p.name)
