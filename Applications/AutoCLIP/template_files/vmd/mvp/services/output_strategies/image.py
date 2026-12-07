from __future__ import annotations
from pathlib import Path
import tkinter as tk
from tkinter import ttk
import matplotlib.pyplot as plt
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk

try:
    from PIL import Image, ImageTk
    PIL_AVAILABLE = True
except ImportError:
    PIL_AVAILABLE = False

from typing import TYPE_CHECKING
from .base import BaseStrategy
if TYPE_CHECKING:
    from ..output_service import OutputService


class ImageStrategy(BaseStrategy):
    """Strategy for rendering PNG images and histogram (.dat) into ttk.Label widgets."""
    
    def can_handle(self, widget, file_path: Path | None, post_dir: str) -> bool:
        if not isinstance(widget, ttk.Label) or not hasattr(widget, 'max_width') or file_path is None:
            return False
        return file_path.suffix.lower() in ['.png'] and file_path.exists()
    
    def render(self, service: 'OutputService', widget, file_path: Path | None, post_dir: str) -> None:
        if file_path is None:
            return
        try:
            ext = file_path.suffix.lower()
            if ext == '.png':
                dat_path = file_path.with_suffix('.dat')
                if dat_path.exists():
                    self._display_histogram(widget, dat_path)
                elif PIL_AVAILABLE:
                    self._display_png_image(widget, file_path)
                else:
                    widget.configure(text='PIL not available for PNG display')
        except Exception as e:
            widget.configure(text=f'[Image Error: {e}]')

    def _display_histogram(self, widget, dat_path: Path):
        """Display histogram from .dat file using matplotlib."""
        with open(dat_path) as f:
            lines = f.readlines()
        # Parse xlabel and ylabel from first line: # XLabel, YLabel
        first_line = lines[0].lstrip('#').strip()
        if ',' in first_line:
            xlabel, ylabel = [label.strip() for label in first_line.split(',', 1)]
        else:
            xlabel, ylabel = first_line, 'Frequency'
        values = [float(line.strip()) for line in lines[1:] if line.strip()]
        
        for child in widget.winfo_children():
            child.destroy()
        
        plot_frame = tk.Frame(widget)
        plot_frame.pack(fill='both', expand=True, padx=5, pady=5)
        fig, ax = plt.subplots(figsize=(6, 4), tight_layout=True)
        ax.hist(values, bins='auto', edgecolor='black')
        ax.set_xlabel(xlabel)
        ax.set_ylabel(ylabel)
        canvas = FigureCanvasTkAgg(fig, master=plot_frame)
        canvas.draw()
        toolbar = NavigationToolbar2Tk(canvas, plot_frame)
        toolbar.update()
        toolbar.pack(side='top', fill='x', padx=2, pady=(0, 2))
        canvas.get_tk_widget().pack(side='top', fill='both', expand=True)
        widget.configure(text='')

    def _display_png_image(self, widget, file_path: Path):
        """Display PNG image with scrolling if needed."""
        image = Image.open(str(file_path))
        
        # Calculate scaling to fit height exactly (leaving room for scrollbar)
        original_width, original_height = image.size
        scrollbar_height = 20  # Reserve space for horizontal scrollbar
        available_height = widget.max_height - scrollbar_height
        scale_factor = available_height / original_height
        new_width = int(original_width * scale_factor)
        new_height = available_height
        
        # Resize image to fit available height
        image = image.resize((new_width, new_height), Image.Resampling.LANCZOS)
        
        # Clear existing content
        for child in widget.winfo_children():
            child.destroy()
        
        # Create main container frame
        container = tk.Frame(widget)
        container.pack(fill='both', expand=True)
        
        # Create canvas and scrollbar
        canvas = tk.Canvas(container, highlightthickness=0, height=new_height)
        scrollbar_h = ttk.Scrollbar(container, orient='horizontal', command=canvas.xview)
        canvas.configure(xscrollcommand=scrollbar_h.set)
        
        # Create frame inside canvas for the image
        image_frame = tk.Frame(canvas)
        canvas_window = canvas.create_window((0, 0), window=image_frame, anchor='nw')
        
        # Add image to the frame
        photo = ImageTk.PhotoImage(image)
        image_label = tk.Label(image_frame, image=photo)
        image_label.pack()
        
        # Keep reference to prevent garbage collection
        widget.image = photo
        
        # Configure scroll region and canvas size
        def configure_scroll_region(event=None):
            canvas.configure(scrollregion=canvas.bbox('all'))
            # Set canvas window height to match image
            canvas.itemconfig(canvas_window, height=new_height)
        
        image_frame.bind('<Configure>', configure_scroll_region)
        
        # Pack widgets with proper sizing
        canvas.pack(side='top', fill='x', expand=False)
        
        # Force initial configuration
        widget.update_idletasks()
        configure_scroll_region()
        
        # Only show scrollbar if image is wider than widget
        if new_width > widget.max_width:
            scrollbar_h.pack(side='bottom', fill='x')
        else:
            scrollbar_h.pack_forget()
        
        widget.configure(text='')

        # Track last rendered size to avoid redundant renders
        widget._last_img_w = new_width
        widget._last_img_h = new_height
        widget._img_src = str(file_path)

        # Debounced re-render on container size change
        def _on_container_configure(event=None):
            try:
                # Debounce
                if hasattr(widget, '_img_resize_after') and widget._img_resize_after:
                    widget.after_cancel(widget._img_resize_after)
            except Exception:
                pass
            def _rerender():
                try:
                    # Only re-render if size meaningfully changed
                    cur_h = getattr(widget, 'max_height', widget.winfo_height())
                    cur_w = getattr(widget, 'max_width', widget.winfo_width())
                    if abs(cur_h - widget._last_img_h) < 3 and abs(cur_w - widget._last_img_w) < 3:
                        return
                    # Re-render using updated constraints
                    self._display_png_image(widget, Path(widget._img_src))
                except Exception:
                    pass
                finally:
                    widget._img_resize_after = None
            try:
                widget._img_resize_after = widget.after(150, _rerender)
            except Exception:
                pass

        try:
            widget.bind('<Configure>', _on_container_configure, add='+')
        except Exception:
            pass
