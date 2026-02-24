"""Session-directory service (replaces the old per-plugin HTTP server).

Instead of spawning ``python -m http.server`` for every plugin session,
the viewer files are now written to a well-known directory on disk and
served as **static files** by Nginx (or the FastAPI launcher).
"""
from __future__ import annotations

import shutil
from pathlib import Path


class SessionDirService:
    """Create / populate / remove an on-disk session directory."""

    @staticmethod
    def create(session_static_dir: Path, assets_src: Path) -> None:
        session_static_dir.mkdir(parents=True, exist_ok=True)
        if not assets_src.exists():
            print(f"Warning: viewer assets directory not found at {assets_src}")
            return
        for item in assets_src.iterdir():
            target = session_static_dir / item.name
            if target.exists():
                continue
            try:
                target.symlink_to(item.resolve())
            except OSError:
                if item.is_dir():
                    shutil.copytree(item, target)
                else:
                    shutil.copy2(item, target)

    @staticmethod
    def destroy(session_static_dir: Path) -> None:
        if session_static_dir and session_static_dir.exists():
            shutil.rmtree(session_static_dir, ignore_errors=True)
