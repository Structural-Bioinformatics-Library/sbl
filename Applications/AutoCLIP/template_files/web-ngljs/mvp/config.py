## TOGEN: THE EXE_NAME AND POST_SCRIPT NEED TO BE UPDATED BY THE GENERATOR
from __future__ import annotations
import os
import uuid
from dataclasses import dataclass, field
from pathlib import Path


# ---------------------------------------------------------------------------
# Environment-driven defaults for the remote/production deployment.
# These are overridden by environment variables so that the same code works
# both locally (``panel serve gui.py``) and behind the Nginx reverse-proxy
# on https://sbl.inria.fr/plugins/.
#
# In local mode (SBL_SERVER_MODE=local, or when no SBL_PUBLIC_HOST is set)
# the session root is a user-writable directory and the URL base matches
# the FastAPI-served /ngl/ mount.
# ---------------------------------------------------------------------------
_server_mode = os.environ.get("SBL_SERVER_MODE", "").lower()
if _server_mode == "remote":
    _IS_LOCAL = False
elif _server_mode == "local":
    _IS_LOCAL = True
else:
    _IS_LOCAL = "SBL_PUBLIC_HOST" not in os.environ

if _IS_LOCAL:
    _DEFAULT_PUBLIC_BASE = os.environ.get(
        "SBL_VIEWER_PUBLIC_BASE_URL",
        "/ngl",
    )
    _DEFAULT_SESSION_ROOT = Path(os.environ.get(
        "SBL_VIEWER_SESSION_ROOT",
        str(Path.home() / ".sbl" / "web_plugins_launcher" / "ngl"),
    ))
else:
    _DEFAULT_PUBLIC_BASE = os.environ.get(
        "SBL_VIEWER_PUBLIC_BASE_URL",
        "/plugins/ngl",                       # Nginx location prefix
    )
    _DEFAULT_SESSION_ROOT = Path(os.environ.get(
        "SBL_VIEWER_SESSION_ROOT",
        "/var/lib/sblwebplugins/ngl",         # Static-file root served by Nginx
    ))


@dataclass(frozen=True)
class AppConfig:
    root_dir: Path               # Folder containing gui.py
    viewer_dir: Path             # Per-session working directory for NGL viewer results
    ngl_assets_dir: Path         # Original ngl_viewer/ with static assets (index.html, JS)
    session_id: str              # Unique session identifier

    # --- remote / static-serving fields --------------------------------
    # On-disk directory where Nginx (or the launcher) will serve static
    # NGL session files from.  Created at runtime by SessionDirManager.
    session_static_dir: Path = field(default=Path("/dev/null"))

    # Public base URL (no trailing slash) under which session directories
    # are reachable by the remote browser.
    viewer_public_base_url: str = ""

    # Executable and post-analysis script names for this plugin/app
    exe_name: str = 'sbl-vorlume-pdb.exe'
    post_script: str = 'vorlume_pdb_plugin_post_analysis.py'
    feedback_url: str = ''

    @property
    def viewer_url_path(self) -> str:
        """Relative URL path to the session viewer directory (for iframe src)."""
        return self.viewer_dir.name

    @property
    def viewer_public_url(self) -> str:
        """Full public URL to the session's ``index.html`` (used in iframes).

        Example: ``/plugins/ngl/a1b2c3d4e5f6/index.html``
        """
        base = self.viewer_public_base_url.rstrip("/")
        return f"{base}/{self.session_id}/index.html"

    @staticmethod
    def discover(root: Path | None = None) -> "AppConfig":
        if root is None:
            root = Path(__file__).resolve().parent.parent
        root = root.resolve()
        sid = uuid.uuid4().hex[:12]
        session_static = _DEFAULT_SESSION_ROOT / sid
        return AppConfig(
            root_dir=root,
            viewer_dir=root / f'.ngl_session_{sid}',
            ngl_assets_dir=root / 'ngl_viewer',
            session_id=sid,
            session_static_dir=session_static,
            viewer_public_base_url=_DEFAULT_PUBLIC_BASE,
        )
