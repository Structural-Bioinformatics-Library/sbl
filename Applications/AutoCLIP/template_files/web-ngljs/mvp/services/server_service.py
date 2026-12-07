"""Session-directory service (replaces the old per-plugin HTTP server).

Instead of spawning ``python -m http.server`` for every plugin session,
the NGL / Three.js viewer files are now written to a well-known directory
on disk and served as **static files** by Nginx (or the FastAPI launcher).

This module provides helpers to create and tear-down that directory.
"""
from __future__ import annotations

import shutil
from pathlib import Path


class SessionDirService:
    """Create / populate / remove an on-disk session directory."""

    @staticmethod
    def create(session_static_dir: Path, assets_src: Path) -> None:
        """Prepare *session_static_dir* with symlinked (or copied) viewer assets.

        Parameters
        ----------
        session_static_dir:
            Target directory that Nginx / the launcher will serve, e.g.
            ``/var/lib/sblwebplugins/ngl/<session_id>/``
        assets_src:
            Source directory containing the static viewer assets
            (``index.html``, JS bundle, etc.).
        """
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
                # Symlinks may fail on some systems (e.g. Windows); copy instead
                if item.is_dir():
                    shutil.copytree(item, target)
                else:
                    shutil.copy2(item, target)

    @staticmethod
    def destroy(session_static_dir: Path) -> None:
        """Remove the session directory (best-effort)."""
        if session_static_dir and session_static_dir.exists():
            shutil.rmtree(session_static_dir, ignore_errors=True)
