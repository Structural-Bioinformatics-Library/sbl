from __future__ import annotations
from pathlib import Path
import panel as pn

from .output_strategies import (
    HtmlViewStrategy,
    PdfStrategy,
    ImageStrategy,
    TextAreaStrategy,
    TabulatorCsvStrategy,
)


class OutputService:
    def __init__(self) -> None:
        self._strategies = [
            HtmlViewStrategy(),
            PdfStrategy(),
            ImageStrategy(),
            TextAreaStrategy(),
            TabulatorCsvStrategy(),
        ]

    def refresh(self, output_widgets: list, post_dir: Path) -> None:
        post_dir_str = str(post_dir)
        for w in output_widgets:
            # Html view strategy doesn't need a concrete fpath
            fpath: Path | None = None
            if hasattr(w, 'file_path'):
                candidate = Path(post_dir) / Path(w.file_path).name
                if candidate.exists():
                    fpath = candidate
            # Find first strategy that can handle this widget/path
            handled = False
            for strat in self._strategies:
                try:
                    if strat.can_handle(w, fpath, post_dir_str):
                        strat.render(self, w, fpath, post_dir_str)
                        handled = True
                        break
                except Exception:
                    # Try next if one strategy fails its can_handle/render
                    continue
            if not handled and isinstance(w, pn.widgets.TextAreaInput) and fpath is not None:
                # Fallback: try to display as text
                try:
                    w.value = fpath.read_text(encoding='utf-8', errors='ignore')
                except Exception as e:
                    w.value = f'[Error: {e}]'

    
