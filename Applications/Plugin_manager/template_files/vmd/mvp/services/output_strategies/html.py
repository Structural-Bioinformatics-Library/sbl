from __future__ import annotations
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
                            frame = HtmlFrame(tab, horizontal_scrollbar=True, vertical_scrollbar=True)
                            frame.pack(fill='both', expand=True)
                            frame.load_file(str(f))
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
                frame = HtmlFrame(widget, horizontal_scrollbar=True, vertical_scrollbar=True)
                frame.pack(fill='both', expand=True)
                frame.load_file(str(file_path))
            except Exception as e:
                ttk.Label(widget, text=f'[HTML Error: {e}]').pack(fill='both', expand=True, padx=5, pady=5)
        else:
            ttk.Label(widget, text='No HTML to display').pack(fill='both', expand=True, padx=5, pady=5)

    def _clear_children(self, widget):
        """Helper to clear all child widgets."""
        for child in widget.winfo_children():
            try:
                child.destroy()
            except:
                pass