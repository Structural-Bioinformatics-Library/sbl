from __future__ import annotations
from dataclasses import dataclass
from pathlib import Path
from typing import Protocol, Optional

from .config import AppConfig
from .services.file_service import FileService
from .services.viewer_service import ViewerService
from .services.notify_service import NotifyService


class ViewPort(Protocol):
    def reload_viewer(self, view_name: Optional[str] = None) -> None: ...
    def refresh_outputs(self, post_dir: Path) -> None: ...


@dataclass
class Presenter:
    config: AppConfig
    files: FileService
    viewer: ViewerService
    notify: NotifyService
    view: ViewPort

    def stage_and_reload(self, post_dir: Path) -> None:
        try:
            # Clean viewer dir first for a fresh state
            self.files.clean(self.config.viewer_dir, ['*.json', '*.pdb'])
            copied = self.viewer.stage_post_outputs(post_dir, self.config.viewer_dir)
            if not copied:
                self.notify.show('info', 'No NGL visualization files (.json) found in post directory.', 5000)
                return

            # Also copy results into the Nginx-served session directory so
            # the remote browser's iframe can actually fetch them.
            static_dir = self.config.session_static_dir
            if static_dir and static_dir.exists():
                self.files.clean(static_dir, ['*.json', '*.pdb'])
                self.viewer.stage_post_outputs(post_dir, static_dir)

            self.notify.show('success', f'Successfully loaded {len(copied)} viewer files: {", ".join(copied)}', 5000)
            preferred = '1.json' if '1.json' in copied else copied[0]
            self.view.reload_viewer(preferred)
        except Exception as e:
            self.notify.show('error', f'NGL visualization failed: {e}', 0)

    def on_post_complete(self, post_dir: Path) -> None:
        """Called when post-analysis outputs are ready; refresh outputs and reload viewer."""
        try:
            self.view.refresh_outputs(post_dir)
        except Exception as e:
            self.notify.show('warning', f'Output refresh failed: {e}', 4000)
        self.stage_and_reload(post_dir)
