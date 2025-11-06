from __future__ import annotations
from dataclasses import dataclass
from pathlib import Path
from typing import Protocol

from .config import VMDConfig
from .services.file_service import FileService
from .services.vmd_service import VMDService
from .services.notify_service import NotifyService


class ViewPort(Protocol):
    def refresh_outputs(self, post_dir: Path) -> None: ...


@dataclass
class Presenter:
    config: VMDConfig
    files: FileService
    vmd: VMDService
    notify: NotifyService
    view: ViewPort

    def on_post_complete(self, post_dir: Path) -> None:
        """Called when post-analysis outputs are ready; refresh outputs and send to VMD."""
        try:
            self.view.refresh_outputs(post_dir)
            self.notify.print_message(f'Output refresh completed for: {post_dir}')
        except Exception as e:
            self.notify.show_warning('Output Refresh Warning', f'Output refresh failed: {e}')
        
        # Send visualization command to VMD
        try:
            self.vmd.visualize(post_dir)
        except Exception as e:
            self.notify.show_warning('VMD Visualization Warning', f'VMD visualization failed: {e}')