"""Output service for refreshing widgets with data using strategy pattern.

Uses the Qt bindings shipped with ChimeraX.
"""

from __future__ import annotations
from pathlib import Path
from Qt import QtWidgets

QTextEdit = QtWidgets.QTextEdit

from .output_strategies import (
    TextStrategy,
    TableStrategy,
    ImageStrategy,
    PdfStrategy,
    HtmlStrategy,
)


class OutputService:
    def __init__(self) -> None:
        self._strategies = [
            TextStrategy(),
            TableStrategy(),
            ImageStrategy(),
            PdfStrategy(),
            HtmlStrategy(),
        ]

    def refresh(self, output_widgets: list, post_dir: Path) -> None:
        """Refresh all output widgets with data from post_dir using strategy pattern."""
        post_dir_str = str(post_dir)
        for widget in output_widgets:
            # Get the expected file path for this widget
            file_path: Path | None = None
            if hasattr(widget, 'file_path'):
                file_path = Path(post_dir) / Path(widget.file_path).name
                if not file_path.exists():
                    file_path = None
            
            # Find first strategy that can handle this widget/path
            handled = False
            for strat in self._strategies:
                try:
                    if strat.can_handle(widget, file_path, post_dir_str):
                        strat.render(self, widget, file_path, post_dir_str)
                        handled = True
                        break
                except Exception:
                    # Try next strategy if one fails
                    continue
            
            if not handled:
                # Fallback for text widgets
                if isinstance(widget, QTextEdit) and file_path is not None:
                    try:
                        content = file_path.read_text(encoding='utf-8', errors='ignore')
                        widget.setReadOnly(False)
                        widget.setPlainText(content)
                        widget.setReadOnly(True)
                    except Exception as e:
                        widget.setReadOnly(False)
                        widget.setPlainText(f'[Error: {e}]')
                        widget.setReadOnly(True)
