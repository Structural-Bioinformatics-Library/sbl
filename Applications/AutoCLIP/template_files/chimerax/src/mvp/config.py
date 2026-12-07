"""Configuration module for the ChimeraX SBL plugin (MVP)."""
## TOGEN: THE EXE_NAME AND POST_SCRIPT, WINDOW TITLE, GEOMETRY AND ENVIRONMENT ARE UPDATED BY THE GENERATOR

from dataclasses import dataclass, field
from pathlib import Path


@dataclass
class ChimeraXConfig:
    # Window settings
    window_title: str = 'vorlume-pdb GUI'
    window_geometry: str = '1200x800'

    # App settings
    exe_name: str = 'sbl-vorlume-pdb.exe'
    post_script: str = 'vorlume_pdb_plugin_post_analysis.py'
    feedback_url: str = ''
    output_dir: str = '/tmp'
    root_dir: Path = Path(__file__).parent.parent

    # Value given to the --viewer flag of post-analysis scripts (the SBL executables get 'vmd':
    # see CmdService.EXECUTABLE_VIEWER)
    viewer: str = 'chimerax'

    # ChimeraX runs its own Python with its own PATH: the SBL environment captured
    # when the plugin was generated (PATH, CONDA_PREFIX, ...) is used to run the tools.
    env_overrides: dict = field(default_factory=lambda: {})

    @classmethod
    def discover(cls) -> 'ChimeraXConfig':
        """Create configuration with default values."""
        return cls()
