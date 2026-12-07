from __future__ import annotations
from pathlib import Path
from typing import TYPE_CHECKING
import os
import glob
import panel as pn

from .base import BaseStrategy
if TYPE_CHECKING:
    from mvp.services.output_service import OutputService

class HtmlViewStrategy(BaseStrategy):
    """Handles custom HTML views with either a single file or a glob of files."""
    def can_handle(self, w, fpath: Path | None, post_dir: str) -> bool:
        return bool(getattr(w, 'is_html_view', False))

    def render(self, service: 'OutputService', w, fpath: Path | None, post_dir: str) -> None:
        try:
            has_glob = hasattr(w, 'files_glob') and bool(getattr(w, 'files_glob', None))
            has_single = hasattr(w, 'file_path') and bool(getattr(w, 'file_path', None))
            if has_glob:
                pattern = os.path.join(post_dir, getattr(w, 'files_glob'))
                matched = sorted(glob.glob(pattern))
                if hasattr(w, 'objects'):
                    w.clear()
                for f in matched:
                    try:
                        html_text = Path(f).read_text(encoding='utf-8', errors='ignore')
                    except Exception as _e:
                        html_text = f'[HTML read error: {_e}]'
                    title = os.path.basename(f)[:24]
                    _pw = (getattr(w, 'width', None) or 900) - 20
                    _ph = (getattr(w, 'height', None) or 700) - 60
                    w.append((title, pn.pane.HTML(html_text, sizing_mode='fixed', width=_pw, height=_ph, styles={'overflow':'auto'})))
            elif has_single:
                file_path = Path(post_dir) / Path(w.file_path).name
                if file_path.exists():
                    try:
                        html_text = file_path.read_text(encoding='utf-8', errors='ignore')
                    except Exception as _e:
                        html_text = f'[HTML read error: {_e}]'
                    inner = getattr(w, 'html_pane', None)
                    if inner is not None:
                        inner.object = html_text
                    else:
                        _pw = (getattr(w, 'width', None) or 900) - 20
                        _ph = (getattr(w, 'height', None) or 700) - 60
                        w.clear(); w.append(pn.pane.HTML(html_text, sizing_mode='fixed', width=_pw, height=_ph, styles={'overflow':'auto'}))
                else:
                    inner = getattr(w, 'html_pane', None)
                    msg = f'No HTML to display. Expected: {file_path}'
                    if inner is not None:
                        inner.object = msg
                    else:
                        w.clear(); w.append(pn.pane.Markdown(msg))
        except Exception as e:
            if hasattr(w, 'html_pane'):
                w.html_pane.object = f'[HTML View Error: {e}]'
            else:
                try:
                    w.clear(); w.append(pn.pane.Markdown(f'[HTML View Error: {e}]'))
                except Exception:
                    pass
