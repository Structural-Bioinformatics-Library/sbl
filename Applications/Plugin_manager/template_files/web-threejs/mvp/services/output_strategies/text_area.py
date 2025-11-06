from __future__ import annotations
from pathlib import Path
from typing import TYPE_CHECKING
import panel as pn

from .base import BaseStrategy
if TYPE_CHECKING:
    from mvp.services.output_service import OutputService

class TextAreaStrategy(BaseStrategy):
    """Handles plain text files for TextAreaInput widgets (non-PDF)."""
    def can_handle(self, w, fpath: Path | None, post_dir: str) -> bool:
        return isinstance(w, pn.widgets.TextAreaInput) and (fpath is not None) and (fpath.suffix.lower() != '.pdf')

    def render(self, service: 'OutputService', w, fpath: Path | None, post_dir: str) -> None:
        if fpath is None:
            return
        try:
            w.value = fpath.read_text(encoding='utf-8', errors='ignore')
        except Exception as e:
            w.value = f'[Error reading text: {e}]'
