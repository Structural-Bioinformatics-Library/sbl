"""Session-directory manager (replaces the old AppServerManager).

Lifecycle:
    1. ``start()`` — creates the static session directory and populates it
       with viewer assets (symlinked or copied).
    2. ``stop()``  — removes the static session directory on cleanup.

No subprocess is started; the directory is served by Nginx / the launcher.
"""
from __future__ import annotations

import atexit
from dataclasses import dataclass
from pathlib import Path

import panel as pn

from .server_service import SessionDirService


@dataclass
class SessionDirManager:
    """Manages an on-disk NGL/Three.js session directory."""

    session_static_dir: Path   # e.g. /var/lib/sblwebplugins/ngl/<session_id>
    assets_src: Path           # e.g. <plugin_root>/ngl_viewer
    _started: bool = False

    def start(self) -> None:
        """Create the session directory and populate it with viewer assets."""
        if self._started:
            return
        try:
            SessionDirService.create(self.session_static_dir, self.assets_src)
            self._started = True
            atexit.register(self.stop)
            try:
                pn.state.on_session_destroyed(lambda ctx: self.stop())
            except Exception:
                pass
            print(
                f"Session directory ready at {self.session_static_dir}"
            )
        except Exception as exc:
            print(f"Error creating session directory: {exc}")

    def stop(self) -> None:
        """Remove the session directory (best-effort)."""
        if self._started:
            try:
                SessionDirService.destroy(self.session_static_dir)
            finally:
                self._started = False


# Backward-compatible alias so existing imports still work during transition.
AppServerManager = SessionDirManager
