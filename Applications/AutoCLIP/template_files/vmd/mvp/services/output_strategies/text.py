from __future__ import annotations
from pathlib import Path
import tkinter as tk
from tkinter import ttk

from typing import TYPE_CHECKING
from .base import BaseStrategy
if TYPE_CHECKING:
    from ..output_service import OutputService


class TextStrategy(BaseStrategy):
    """Strategy for rendering text files into tk.Text widgets."""
    
    def can_handle(self, widget, file_path: Path | None, post_dir: str) -> bool:
        return isinstance(widget, tk.Text) and file_path is not None and file_path.exists()
    
    def render(self, service: 'OutputService', widget, file_path: Path | None, post_dir: str) -> None:
        if file_path is None:
            return
        try:
            content = file_path.read_text(encoding='utf-8', errors='ignore')
            widget.configure(state='normal')
            widget.delete('1.0', 'end')
            widget.insert('1.0', content)
            widget.configure(state='disabled')
            
            # Add vertical scrollbar if not already present
            if not hasattr(widget, 'scrollbar_added'):
                # Create scrollbar
                scrollbar_v = ttk.Scrollbar(widget.master, orient='vertical', command=widget.yview)
                widget.configure(yscrollcommand=scrollbar_v.set)
                
                # Get current widget position and size
                widget_info = widget.place_info()
                if widget_info:
                    x = int(widget_info['x'])
                    y = int(widget_info['y'])
                    width = int(widget_info['width'])
                    height = int(widget_info['height'])
                    
                    # Adjust text widget width to make room for scrollbar
                    scrollbar_width = 20
                    widget.place(x=x, y=y, width=width-scrollbar_width, height=height)
                    
                    # Place scrollbar next to text widget
                    scrollbar_v.place(x=x+width-scrollbar_width, y=y, width=scrollbar_width, height=height)
                    
                    # Mark that scrollbar has been added
                    widget.scrollbar_added = True
                    widget.scrollbar_v = scrollbar_v
        except Exception as e:
            widget.configure(state='normal')
            widget.delete('1.0', 'end')
            widget.insert('1.0', f'[Error loading text: {e}]')
            widget.configure(state='disabled')
            