from __future__ import annotations
from pathlib import Path
from typing import TYPE_CHECKING
import panel as pn
import plotly.graph_objects as go

from .base import BaseStrategy
if TYPE_CHECKING:
    from mvp.services.output_service import OutputService

class ImageStrategy(BaseStrategy):
    """Displays .png images or, if a .dat with same basename exists, uses OutputService to render a histogram."""
    def can_handle(self, w, fpath: Path | None, post_dir: str) -> bool:
        if fpath is None:
            return False
        return fpath.suffix.lower() == '.png' and hasattr(w, 'append')

    def _display_hist_plot(self, w, dat_path: Path) -> None:
        lines = Path(dat_path).read_text().splitlines()
        first_line = lines[0].lstrip('#').strip() if lines else ''
        if ',' in first_line:
            xlabel, ylabel = [label.strip() for label in first_line.split(',', 1)]
        else:
            xlabel, ylabel = first_line, 'Frequency'
        values = [float(l.strip()) for l in lines[1:] if l.strip()]
        fig = go.Figure(); fig.add_trace(go.Histogram(x=values))
        fig.update_layout(xaxis_title=xlabel, yaxis_title=ylabel, template='plotly_white')
        w.append(pn.pane.Plotly(fig, sizing_mode='stretch_both'))

    def render(self, service: 'OutputService', w, fpath: Path | None, post_dir: str) -> None:
        if fpath is None:
            return
        try:
            w.clear()
        except Exception:
            pass
        dat_path = fpath.with_suffix('.dat')
        if dat_path.exists():
            self._display_hist_plot(w, dat_path)
        else:
            w.append(pn.pane.PNG(str(fpath), sizing_mode='stretch_both'))
