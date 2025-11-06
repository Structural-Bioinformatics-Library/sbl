## TOGEN: THE EXE_NAME AND POST_SCRIPT NEED TO BE UPDATED BY THE GENERATOR
from __future__ import annotations
from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class AppConfig:
    root_dir: Path           # Folder containing gui.py
    viewer_dir: Path         # root_dir / 'threejs_viewer'
    server_port: int = 8000
    # Executable and post-analysis script names for this plugin/app
    exe_name: str = 'sbl-vorlume-pdb.exe'
    post_script: str = 'vorlume_pdb_plugin_post_analysis.py'

    @staticmethod
    def discover(root: Path | None = None) -> "AppConfig":
        if root is None:
            root = Path(__file__).resolve().parent.parent
        root = root.resolve()
        return AppConfig(root_dir=root, viewer_dir=root / 'threejs_viewer')
