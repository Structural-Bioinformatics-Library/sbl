## TOGEN: THE EXE_NAME AND POST_SCRIPT, WINDOW TITLE AND GEOMETRY NEED TO BE UPDATED BY THE GENERATOR
from __future__ import annotations
from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class VMDConfig:
    root_dir: Path           # Folder containing gui.py
    output_dir: str = '/tmp'
    vmd_port: int = 5555
    # Executable and post-analysis script names for this plugin/app
    exe_name: str = 'sbl-vorlume-pdb.exe'
    post_script: str = 'vorlume_pdb_plugin_post_analysis.py'
    feedback_url: str = ''
    # Window settings
    window_title: str = 'vorlume-pdb GUI'
    window_geometry: str = '1200x800'

    @staticmethod
    def discover(root: Path | None = None) -> "VMDConfig":
        if root is None:
            root = Path(__file__).resolve().parent.parent
        root = root.resolve()
        return VMDConfig(root_dir=root)