from __future__ import annotations
from typing import TYPE_CHECKING
from pathlib import Path

if TYPE_CHECKING:
    from mvp.services.output_service import OutputService

class BaseStrategy:
    def can_handle(self, w, fpath: Path | None, post_dir: str) -> bool:
        raise NotImplementedError

    def render(self, service: 'OutputService', w, fpath: Path | None, post_dir: str) -> None:
        raise NotImplementedError
