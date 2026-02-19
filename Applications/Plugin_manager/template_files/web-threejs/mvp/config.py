## TOGEN: THE EXE_NAME AND POST_SCRIPT NEED TO BE UPDATED BY THE GENERATOR
from __future__ import annotations
import uuid
from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class AppConfig:
    root_dir: Path           # Folder containing gui.py
    viewer_dir: Path         # Per-session working directory for viewer results
    viewer_assets_dir: Path  # Original threejs_viewer/ with static assets
    session_id: str          # Unique session identifier
    server_port: int = 8000
    # Executable and post-analysis script names for this plugin/app
    exe_name: str = 'sbl-vorlume-pdb.exe'
    post_script: str = 'vorlume_pdb_plugin_post_analysis.py'

    @property
    def viewer_url_path(self) -> str:
        """Relative URL path to the session viewer directory (for iframe src)."""
        return self.viewer_dir.name

    @staticmethod
    def discover(root: Path | None = None) -> "AppConfig":
        if root is None:
            root = Path(__file__).resolve().parent.parent
        root = root.resolve()
        sid = uuid.uuid4().hex[:12]
        return AppConfig(
            root_dir=root,
            viewer_dir=root / f'.threejs_session_{sid}',
            viewer_assets_dir=root / 'threejs_viewer',
            session_id=sid,
        )
