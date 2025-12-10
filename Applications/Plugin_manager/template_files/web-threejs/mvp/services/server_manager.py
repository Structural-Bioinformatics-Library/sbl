from __future__ import annotations
from dataclasses import dataclass
from pathlib import Path
import atexit
import socket
import time
import panel as pn

from .server_service import ServerService, ServerHandle


@dataclass
class AppServerManager:
    root_dir: Path
    port: int
    handle: ServerHandle | None = None

    def _get_free_port(self) -> int:
        """Return a free TCP port, preferring the configured one if available.

        This allows multiple Panel apps (and their THREE.js viewer servers) to
        run concurrently without hard port clashes: we first try the preferred
        ``self.port`` and fall back to an ephemeral OS-assigned port if it is
        already in use.
        """
        preferred = self.port
        if preferred:
            s = socket.socket()
            try:
                s.bind(("127.0.0.1", preferred))
                return preferred
            except OSError:
                pass
            finally:
                s.close()

        with socket.socket() as s:
            s.bind(("127.0.0.1", 0))
            return s.getsockname()[1]

    def start(self) -> None:
        if self.handle:
            return
        try:
            # Resolve an available port (respecting the preferred config value
            # when possible) and remember it so the GUI can build the iframe
            # URL with the actual port.
            self.port = self._get_free_port()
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
