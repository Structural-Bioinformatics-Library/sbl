"""Text rendering strategy for PyMOL."""

from __future__ import annotations
from pathlib import Path
from pymol.Qt import QtWidgets

QTextEdit = QtWidgets.QTextEdit

from typing import TYPE_CHECKING
from .base import BaseStrategy
if TYPE_CHECKING:
    from ..output_service import OutputService


class TextStrategy(BaseStrategy):
    """Strategy for rendering text files into QTextEdit widgets."""
    
    def can_handle(self, widget, file_path: Path | None, post_dir: str) -> bool:
        return isinstance(widget, QTextEdit) and file_path is not None and file_path.exists()
    
    def render(self, service: 'OutputService', widget: QTextEdit, file_path: Path | None, post_dir: str) -> None:
        if file_path is None:
            return
        try:
            content = file_path.read_text(encoding='utf-8', errors='ignore')
            widget.setReadOnly(False)
            widget.setPlainText(content)
            widget.setReadOnly(True)
        except Exception as e:
            widget.setReadOnly(False)
            widget.setPlainText(f'[Error loading text: {e}]')
            widget.setReadOnly(True)
