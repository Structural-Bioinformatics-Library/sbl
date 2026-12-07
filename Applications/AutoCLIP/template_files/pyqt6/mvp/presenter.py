"""Presenter for PyMol plugin - orchestrates services following VMD pattern."""

from __future__ import annotations
from dataclasses import dataclass
from pathlib import Path
from typing import Protocol

from .config import PyMolConfig
from .services.file_service import FileService
from .services.pymol_service import PyMolService
from .services.notify_service import NotifyService


class ViewPort(Protocol):
    def refresh_outputs(self, post_dir: Path) -> None: ...


@dataclass
class Presenter:
    config: PyMolConfig
    files: FileService
    pymol: PyMolService
    notify: NotifyService
    view: ViewPort

    def on_post_complete(self, post_dir: Path) -> None:
        """Called when post-analysis outputs are ready; refresh outputs and send to PyMOL."""
        try:
            self.view.refresh_outputs(post_dir)
            self.notify.print_message(f'Output refresh completed for: {post_dir}')
        except Exception as e:
            self.notify.show_warning('Output Refresh Warning', f'Output refresh failed: {e}')
        
        # Send visualization command to PyMOL
        try:
            self.pymol.visualize(post_dir)
        except Exception as e:
            self.notify.show_warning('PyMOL Visualization Warning', f'PyMOL visualization failed: {e}')
