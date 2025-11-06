from __future__ import annotations
from dataclasses import dataclass
from pathlib import Path
import atexit
import time
import panel as pn

from .server_service import ServerService, ServerHandle


@dataclass
class AppServerManager:
    root_dir: Path
    port: int
    handle: ServerHandle | None = None

    def start(self) -> None:
        if self.handle:
            return
        try:
            self.handle = ServerService().start(self.root_dir, self.port)
            atexit.register(self.stop)
            try:
                pn.state.on_session_destroyed(lambda session_context: self.stop())
            except Exception:
                pass
            time.sleep(0.5)
        except Exception as e:
            print(f'Error starting server: {e}')

    def stop(self) -> None:
        if self.handle:
            try:
                ServerService().stop(self.handle)
            finally:
                self.handle = None
