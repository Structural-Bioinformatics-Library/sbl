"""Presenter for the ChimeraX plugin - orchestrates services following the VMD/PyMOL pattern."""

from __future__ import annotations
from dataclasses import dataclass
from pathlib import Path
from typing import Protocol

from .config import ChimeraXConfig
from .services.file_service import FileService
from .services.chimerax_service import ChimeraXService
from .services.notify_service import NotifyService


class ViewPort(Protocol):
    def refresh_outputs(self, post_dir: Path) -> None: ...


@dataclass
class Presenter:
    config: ChimeraXConfig
    files: FileService
    viewer: ChimeraXService
    notify: NotifyService
    view: ViewPort

    def on_post_complete(self, post_dir: Path | None, output_dir: Path | None = None, input_file: str = '') -> None:
        """Called when a run (and its post-analysis) is done; refresh outputs and update ChimeraX."""
        if post_dir is not None:
            try:
                self.view.refresh_outputs(post_dir)
                self.notify.print_message(f'Output refresh completed for: {post_dir}')
            except Exception as e:
                self.notify.show_warning('Output Refresh Warning', f'Output refresh failed: {e}')

        try:
            self.viewer.visualize(post_dir=post_dir, output_dir=output_dir, input_file=input_file)
        except Exception as e:
            self.notify.show_warning('ChimeraX Visualization Warning', f'ChimeraX visualization failed: {e}')
