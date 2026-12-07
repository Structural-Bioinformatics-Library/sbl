"""Configuration module for PyMol SBL plugin (MVP)."""
## TOGEN: THE EXE_NAME AND POST_SCRIPT, WINDOW TITLE AND GEOMETRY NEED TO BE UPDATED BY THE GENERATOR

from dataclasses import dataclass
import os
from pathlib import Path


@dataclass
class PyMolConfig:
    # Window settings
    window_title: str = 'vorlume-pdb GUI'
    window_geometry: str = '1200x800'
    
    # App settings
    exe_name: str = 'sbl-vorlume-pdb.exe'
    post_script: str = 'vorlume_pdb_plugin_post_analysis.py'
    feedback_url: str = ''
    output_dir: str = '/tmp'
    root_dir: Path = Path(__file__).parent.parent
    
    @classmethod
    def discover(cls) -> 'PyMolConfig':
        """Create configuration with default values."""
        return cls()
