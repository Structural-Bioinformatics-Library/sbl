from __future__ import annotations
import base64
import re
from pathlib import Path
import tkinter as tk
from tkinter import ttk

try:
    from tkinterweb import HtmlFrame
    TKHTML_AVAILABLE = True
except ImportError:
    TKHTML_AVAILABLE = False

from typing import TYPE_CHECKING
from .base import BaseStrategy
if TYPE_CHECKING:
    from ..output_service import OutputService


class HtmlStrategy(BaseStrategy):
    """Strategy for rendering HTML files using tkinterweb."""
    _DATA_IMAGE_RE = re.compile(
        r"""src=(?P<quote>['"])data:image/(?P<ext>png|jpeg|jpg|gif);base64,(?P<data>[^'"]+)(?P=quote)""",
        re.IGNORECASE,
    )
    
    def can_handle(self, widget, file_path: Path | None, post_dir: str) -> bool:
        if not (isinstance(widget, tk.Frame) and getattr(widget, 'is_html_view', False)):
            return False
        # Single HTML file assigned to widget
        if file_path is not None and file_path.suffix.lower() in ('.html', '.htm') and file_path.exists():
            return True
        # Or a glob pattern to render multiple HTML files as tabs
        if hasattr(widget, 'files_glob') and getattr(widget, 'files_glob', None):
            return True
        return False
    
    def render(self, service: 'OutputService', widget, file_path: Path | None, post_dir: str) -> None:
        self._clear_children(widget)
        if not TKHTML_AVAILABLE:
            expected = file_path or getattr(widget, 'files_glob', '')
            label = ttk.Label(widget, text=f'tkinterweb not installed. Cannot render: {expected}', foreground='red')
            label.pack(fill='both', expand=True, padx=5, pady=5)
            return
        
        # If a glob is provided, render multiple HTML files as tabs
        if hasattr(widget, 'files_glob') and getattr(widget, 'files_glob', None):
            try:
                import glob as _glob
                pattern = str(Path(post_dir) / widget.files_glob)
                matches = [Path(p) for p in sorted(_glob.glob(pattern))]
                if matches:
                    nb = ttk.Notebook(widget)
                    nb.pack(fill='both', expand=True)
                    for f in matches:
                        tab = ttk.Frame(nb)
                        nb.add(tab, text=f.name[:20])
                        try:
                            display_file = self._prepare_html_file(f, Path(post_dir))
                            frame = self._create_html_frame(tab)
                            frame.pack(fill='both', expand=True)
                            frame.load_file(str(display_file))
                        except Exception as e:
                            ttk.Label(tab, text=f'[HTML Error: {e}]').pack(fill='both', expand=True, padx=5, pady=5)
                else:
                    ttk.Label(widget, text=f'No HTML files match: {widget.files_glob}').pack(fill='both', expand=True, padx=5, pady=5)
            except Exception as e:
                ttk.Label(widget, text=f'[HTML Error: {e}]').pack(fill='both', expand=True, padx=5, pady=5)
            return
        
        # Fallback to single file viewer
        if file_path is not None and file_path.exists():
            try:
                display_file = self._prepare_html_file(file_path, Path(post_dir))
                frame = self._create_html_frame(widget)
                frame.pack(fill='both', expand=True)
                frame.load_file(str(display_file))
            except Exception as e:
                ttk.Label(widget, text=f'[HTML Error: {e}]').pack(fill='both', expand=True, padx=5, pady=5)
        else:
            ttk.Label(widget, text='No HTML to display').pack(fill='both', expand=True, padx=5, pady=5)

    def _create_html_frame(self, parent):
        try:
            return HtmlFrame(
                parent,
                horizontal_scrollbar=True,
                vertical_scrollbar=True,
                messages_enabled=False,
            )
        except TypeError:
            return HtmlFrame(parent, horizontal_scrollbar=True, vertical_scrollbar=True)

    def _prepare_html_file(self, html_file: Path, post_dir: Path) -> Path:
        """Rewrite embedded data images to local files for tkinterweb."""
        try:
            text = html_file.read_text(encoding='utf-8', errors='ignore')
        except Exception:
            return html_file
        if not self._DATA_IMAGE_RE.search(text):
            return html_file

        asset_dir = post_dir / '.tkinterweb_assets' / html_file.stem
        html_dir = post_dir / '.tkinterweb_html'
        asset_dir.mkdir(parents=True, exist_ok=True)
        html_dir.mkdir(parents=True, exist_ok=True)

        counter = {'value': 0}

        def replace(match):
            counter['value'] += 1
            ext = match.group('ext').lower()
            if ext == 'jpeg':
                ext = 'jpg'
            asset_path = asset_dir / f'image_{counter["value"]}.{ext}'
            try:
                asset_path.write_bytes(base64.b64decode(match.group('data'), validate=False))
            except Exception:
                return match.group(0)
            quote = match.group('quote')
            return f'src={quote}{asset_path.resolve().as_uri()}{quote}'

        rewritten = self._DATA_IMAGE_RE.sub(replace, text)
        prepared = html_dir / html_file.name
        try:
            prepared.write_text(rewritten, encoding='utf-8')
        except Exception:
            return html_file
        return prepared

    def _clear_children(self, widget):
        """Helper to clear all child widgets."""
        for child in widget.winfo_children():
            try:
                child.destroy()
            except:
                pass
