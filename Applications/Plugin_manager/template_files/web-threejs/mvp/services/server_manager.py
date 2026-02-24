"""Session-directory manager (replaces the old AppServerManager).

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
    session_static_dir: Path
    assets_src: Path
    _started: bool = False

    def start(self) -> None:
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
            print(f"Session directory ready at {self.session_static_dir}")
        except Exception as exc:
            print(f"Error creating session directory: {exc}")

    def stop(self) -> None:
        if self._started:
            try:
                SessionDirService.destroy(self.session_static_dir)
            finally:
                self._started = False


AppServerManager = SessionDirManager
