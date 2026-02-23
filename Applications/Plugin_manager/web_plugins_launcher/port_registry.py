"""File-backed port-pool registry for Panel plugin servers.

Allocates ports from a fixed range (default 9100–9199) so that every Panel
server gets a deterministic, reverse-proxy-friendly port instead of a random
OS-assigned ephemeral port.

Design choices
--------------
* **File-backed** – a small JSON file tracks which ports are in use and by
  which plugin.  This survives launcher restarts and makes the state
  inspectable (``cat /var/lib/sblwebplugins/port_registry.json``).
* **File-locking** – ``fcntl.flock`` (POSIX) provides mutual exclusion so
  concurrent launcher processes (or threads) cannot double-allocate.
* **Stale-entry cleanup** – on every allocate/release call the registry
  validates that the recorded PID is still alive; dead entries are reaped
  automatically.
* **Collision-free** – if all ports in the pool are occupied the caller gets
  a clear ``PortPoolExhausted`` error rather than a silent fallback.
"""
from __future__ import annotations

import fcntl
import json
import os
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Optional

# ── defaults ────────────────────────────────────────────────────────────────
PORT_RANGE_START: int = int(os.environ.get("SBL_PORT_RANGE_START", "9100"))
PORT_RANGE_END: int = int(os.environ.get("SBL_PORT_RANGE_END", "9199"))

_DEFAULT_REGISTRY_DIR = Path(
    os.environ.get("SBL_PORT_REGISTRY_DIR", "/var/lib/sblwebplugins")
)
_REGISTRY_FILENAME = "port_registry.json"


class PortPoolExhausted(RuntimeError):
    """Raised when every port in the pool is already allocated."""


@dataclass
class PortAllocation:
    """A single port allocation record."""
    port: int
    plugin_name: str
    pid: int
    allocated_at: float          # ``time.time()`` epoch


class PortRegistry:
    """Thread-safe, file-backed port pool.

    Parameters
    ----------
    port_start, port_end:
        Inclusive range of ports to manage (default 9100–9199).
    registry_dir:
        Directory where the JSON registry file is stored.
    """

    def __init__(
        self,
        port_start: int = PORT_RANGE_START,
        port_end: int = PORT_RANGE_END,
        registry_dir: Path = _DEFAULT_REGISTRY_DIR,
    ) -> None:
        self._port_start = port_start
        self._port_end = port_end
        self._pool = set(range(port_start, port_end + 1))
        self._registry_path = registry_dir / _REGISTRY_FILENAME
        registry_dir.mkdir(parents=True, exist_ok=True)

    # ── public API ──────────────────────────────────────────────────────────

    def allocate(self, plugin_name: str, pid: int) -> int:
        """Reserve the next free port for *plugin_name*.

        Returns the allocated port number.
        Raises ``PortPoolExhausted`` if no ports remain.
        """
        with self._locked_state() as state:
            self._reap_dead(state)
            used_ports = {int(p) for p in state}
            available = sorted(self._pool - used_ports)
            if not available:
                raise PortPoolExhausted(
                    f"All ports in {self._port_start}–{self._port_end} are allocated"
                )
            port = available[0]
            state[str(port)] = {
                "plugin_name": plugin_name,
                "pid": pid,
                "allocated_at": time.time(),
            }
            return port

    def release(self, port: int) -> bool:
        """Free *port* so it can be reused.  Returns ``True`` if it was allocated."""
        with self._locked_state() as state:
            return state.pop(str(port), None) is not None

    def release_by_plugin(self, plugin_name: str) -> Optional[int]:
        """Free the port currently held by *plugin_name*.  Returns the port or ``None``."""
        with self._locked_state() as state:
            for port_str, info in list(state.items()):
                if info.get("plugin_name") == plugin_name:
                    del state[port_str]
                    return int(port_str)
            return None

    def update_pid(self, port: int, new_pid: int) -> bool:
        """Update the PID recorded for an existing allocation.  Returns ``True`` on success."""
        with self._locked_state() as state:
            entry = state.get(str(port))
            if entry is None:
                return False
            entry["pid"] = new_pid
            return True

    def release_all(self) -> int:
        """Free every allocation.  Returns how many were released."""
        with self._locked_state() as state:
            n = len(state)
            state.clear()
            return n

    def get(self, plugin_name: str) -> Optional[int]:
        """Return the port allocated to *plugin_name*, or ``None``."""
        with self._locked_state() as state:
            self._reap_dead(state)
            for port_str, info in state.items():
                if info.get("plugin_name") == plugin_name:
                    return int(port_str)
            return None

    def snapshot(self) -> Dict[int, PortAllocation]:
        """Return a copy of all live allocations (after reaping dead entries)."""
        with self._locked_state() as state:
            self._reap_dead(state)
            result: Dict[int, PortAllocation] = {}
            for port_str, info in state.items():
                result[int(port_str)] = PortAllocation(
                    port=int(port_str),
                    plugin_name=info["plugin_name"],
                    pid=info["pid"],
                    allocated_at=info["allocated_at"],
                )
            return result

    # ── internals ───────────────────────────────────────────────────────────

    class _locked_state:
        """Context manager that reads the registry, yields a mutable dict,
        and writes it back — all under an exclusive file lock."""

        def __init__(self, registry: "PortRegistry") -> None:
            self._path = registry._registry_path
            self._fd: Optional[int] = None
            self._state: Dict = {}

        def __enter__(self) -> Dict:
            # Open (or create) the file and acquire an exclusive lock
            self._fd = os.open(
                str(self._path),
                os.O_RDWR | os.O_CREAT,
                0o644,
            )
            fcntl.flock(self._fd, fcntl.LOCK_EX)
            # Read current state
            try:
                raw = os.pread(self._fd, 1 << 20, 0)  # up to 1 MiB
                self._state = json.loads(raw) if raw.strip() else {}
            except (json.JSONDecodeError, ValueError):
                self._state = {}
            return self._state

        def __exit__(self, exc_type, exc_val, exc_tb):
            if self._fd is None:
                return
            try:
                if exc_type is None:
                    # Write back the (possibly modified) state
                    data = json.dumps(self._state, indent=2).encode()
                    os.ftruncate(self._fd, 0)
                    os.pwrite(self._fd, data, 0)
            finally:
                fcntl.flock(self._fd, fcntl.LOCK_UN)
                os.close(self._fd)
                self._fd = None

        # Allow ``with self._locked_state() as state:`` via __init__ receiving
        # the registry instance.  The nested class approach requires passing
        # the outer (PortRegistry) instance — handle that by overriding
        # __init_subclass__ or, more simply, by making ``_locked_state`` a
        # method that returns the context manager.

    # Override so ``self._locked_state()`` works as a call.
    def _locked_state(self):  # type: ignore[override]
        return PortRegistry._locked_state(self)

    @staticmethod
    def _reap_dead(state: Dict) -> None:
        """Remove entries whose PID is no longer alive."""
        dead_ports = []
        for port_str, info in state.items():
            pid = info.get("pid")
            if pid is not None and not _pid_alive(pid):
                dead_ports.append(port_str)
        for p in dead_ports:
            del state[p]


def _pid_alive(pid: int) -> bool:
    """Return True if *pid* exists (works on macOS/Linux)."""
    try:
        os.kill(pid, 0)
        return True
    except (OSError, ProcessLookupError):
        return False
