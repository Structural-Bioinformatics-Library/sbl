from __future__ import annotations
from dataclasses import dataclass
from pathlib import Path
import subprocess
import sys
import time

@dataclass
class ServerHandle:
    proc: subprocess.Popen

class ServerService:
    def start(self, root_dir: Path, port: int = 8000) -> ServerHandle:
        cmd = [sys.executable or 'python3', '-m', 'http.server', str(port)]
        proc = subprocess.Popen(
            cmd,
            cwd=str(root_dir),
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
            text=True,
        )
        time.sleep(1.0)
        return ServerHandle(proc=proc)

    def stop(self, handle: ServerHandle) -> None:
        if not handle or not handle.proc:
            return
        try:
            if handle.proc.poll() is None:
                handle.proc.terminate()
                try:
                    handle.proc.wait(timeout=5)
                except subprocess.TimeoutExpired:
                    handle.proc.kill()
        finally:
            pass
