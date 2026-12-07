from __future__ import annotations
from pathlib import Path
import shutil
import time
import os

class FileService:
    def copy_with_bump(self, src: Path, dst: Path, bump_seconds: float = 2.0) -> None:
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(src, dst)
        try:
            ts = time.time() + bump_seconds
            os.utime(dst, (ts, ts))
        except Exception:
            pass

    def clean(self, dir_path: Path, patterns: list[str]) -> None:
        try:
            if not dir_path.exists() or not dir_path.is_dir():
                return
            for pat in patterns:
                for f in dir_path.glob(pat):
                    try:
                        if f.is_file():
                            f.unlink()
                    except Exception:
                        pass
        except Exception:
            pass

    def iter_glob(self, dir_path: Path, pattern: str) -> list[Path]:
        try:
            return sorted(dir_path.glob(pattern))
        except Exception:
            return []
