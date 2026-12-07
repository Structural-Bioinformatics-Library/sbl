from __future__ import annotations
import importlib
import io
import sys
from pathlib import Path
import tkinter as tk
from tkinter import ttk

from typing import TYPE_CHECKING

# Modules needed to render PDFs, with install hints (pip / Fedora dnf / Debian apt).
_PDF_DEPENDENCIES = (
    ('fitz', 'PyMuPDF', 'pip install pymupdf | dnf install python3-PyMuPDF | apt install python3-fitz'),
    ('PIL.Image', 'Pillow', 'pip install pillow | dnf install python3-pillow | apt install python3-pil'),
    ('PIL.ImageTk', 'Pillow Tk support', 'pip install pillow | dnf install python3-pillow-tk | apt install python3-pil.imagetk'),
)


def _find_missing_pdf_dependencies() -> list[str]:
    """Return one human-readable line per PDF dependency that cannot be imported."""
    missing = []
    for module, package, hint in _PDF_DEPENDENCIES:
        try:
            importlib.import_module(module)
        except ImportError as e:
            missing.append(f'- {package} (import {module} failed: {e})\n  install: {hint}')
    return missing


PDF_MISSING_DEPENDENCIES = _find_missing_pdf_dependencies()
if not PDF_MISSING_DEPENDENCIES:
    import fitz  # PyMuPDF
    from PIL import Image, ImageTk

_missing_reported = False
from .base import BaseStrategy
if TYPE_CHECKING:
    from ..output_service import OutputService


class PdfStrategy(BaseStrategy):
    """Strategy for rendering PDF files into ttk.Label widgets with zoom and paging."""

    def can_handle(self, widget, file_path: Path | None, post_dir: str) -> bool:
        if not isinstance(widget, ttk.Label) or not hasattr(widget, 'max_width') or file_path is None:
            return False
        # Claim PDFs even when dependencies are missing, so render() can explain why.
        return file_path.suffix.lower() == '.pdf' and file_path.exists()

    def render(self, service: 'OutputService', widget, file_path: Path | None, post_dir: str) -> None:
        if file_path is None:
            return
        if PDF_MISSING_DEPENDENCIES:
            self._report_missing_dependencies(widget, file_path)
            return
        try:
            self._display_pdf_viewer(widget, file_path)
        except Exception as e:
            widget.configure(text=f'[PDF Error: {e}]')

    def _report_missing_dependencies(self, widget, file_path: Path) -> None:
        """Show which modules are missing in the widget and, once, on stderr."""
        global _missing_reported
        message = (
            f'Cannot display {file_path.name}: missing Python modules for\n'
            f'{sys.executable}\n'
            + '\n'.join(PDF_MISSING_DEPENDENCIES)
        )
        wraplength = max(200, getattr(widget, 'max_width', 400) - 20)
        widget.configure(text=message, foreground='darkred', justify='left', wraplength=wraplength)
        if not _missing_reported:
            print(f'[SBL plugin] {message}', file=sys.stderr)
            _missing_reported = True

    def _display_pdf_viewer(self, widget, file_path: Path):
        """Display a zoomable PDF viewer in the widget."""
        # Clear existing content
        for child in widget.winfo_children():
            child.destroy()
        
        # Open PDF document
        pdf_doc = fitz.open(str(file_path))
        
        # Create main container
        container = tk.Frame(widget)
        container.pack(fill='both', expand=True)
        
        # Determine title from pdftitles.txt or fallback to filename-based detection
        post_dir = Path(file_path).parent
        pdf_titles = self._load_pdf_titles(post_dir)
        file_name = Path(file_path).name
        
        title_text = pdf_titles.get(file_name, 'PDF Viewer')

        # Create title frame
        title_frame = tk.Frame(container)
        title_frame.pack(side='top', fill='x', padx=2, pady=(2, 0))
        
        # Add title label
        title_label = tk.Label(title_frame, text=title_text, font=('Helvetica', 14, 'bold'), fg='darkblue')
        title_label.pack()
        
        # Create control frame
        controls = tk.Frame(container)
        controls.pack(side='top', fill='x', padx=2, pady=2)
        
        # Initialize viewer state
        current_page = 0
        zoom_level = 1.0
        pdf_images = []  # Store rendered pages
        
        # Create canvas for PDF display
        canvas_frame = tk.Frame(container)
        canvas_frame.pack(fill='both', expand=True)
        
        pdf_canvas = tk.Canvas(canvas_frame, highlightthickness=0, bg='white')
        v_scroll = ttk.Scrollbar(canvas_frame, orient='vertical', command=pdf_canvas.yview)
        h_scroll = ttk.Scrollbar(canvas_frame, orient='horizontal', command=pdf_canvas.xview)
        pdf_canvas.configure(yscrollcommand=v_scroll.set, xscrollcommand=h_scroll.set)
        
        # Pack scrollbars and canvas
        v_scroll.pack(side='right', fill='y')
        h_scroll.pack(side='bottom', fill='x')
        pdf_canvas.pack(side='left', fill='both', expand=True)
        
        # Control variables
        page_var = tk.StringVar(value=f'1 / {len(pdf_doc)}')
        zoom_var = tk.StringVar(value='100%')
        
        def render_page():
            """Render the current page at current zoom level."""
            nonlocal current_page, zoom_level
            
            if not (0 <= current_page < len(pdf_doc)):
                return
                
            # Get page and render at zoom level
            page = pdf_doc[current_page]
            mat = fitz.Matrix(zoom_level, zoom_level)
            pix = page.get_pixmap(matrix=mat)
            
            # Convert to PIL Image then to PhotoImage
            img_data = pix.tobytes('ppm')
            pil_image = Image.open(io.BytesIO(img_data))
            photo = ImageTk.PhotoImage(pil_image)
            
            # Store reference to prevent garbage collection
            pdf_images.append(photo)
            if len(pdf_images) > 5:  # Keep only recent images
                pdf_images.pop(0)
            
            # Clear canvas and add image
            pdf_canvas.delete('all')
            pdf_canvas.create_image(0, 0, anchor='nw', image=photo)
            
            # Update scroll region
            pdf_canvas.configure(scrollregion=pdf_canvas.bbox('all'))
            
            # Update status
            page_var.set(f'{current_page + 1} / {len(pdf_doc)}')
            zoom_var.set(f'{int(zoom_level * 100)}%')
        
        def zoom_in():
            nonlocal zoom_level
            zoom_level = min(zoom_level * 1.2, 5.0)
            render_page()
        
        def zoom_out():
            nonlocal zoom_level
            zoom_level = max(zoom_level / 1.2, 0.2)
            render_page()
        
        def zoom_fit():
            nonlocal zoom_level
            if len(pdf_doc) > 0:
                page = pdf_doc[current_page]
                page_rect = page.rect
                
                # Calculate zoom to fit width (account for title and controls)
                available_width = widget.max_width - 50  # Account for scrollbars
                available_height = widget.max_height - 110  # Account for title and controls
                
                width_scale = available_width / page_rect.width
                height_scale = available_height / page_rect.height
                zoom_level = min(width_scale, height_scale, 2.0)
                render_page()
        
        def prev_page():
            nonlocal current_page
            if current_page > 0:
                current_page -= 1
                render_page()
        
        def next_page():
            nonlocal current_page
            if current_page < len(pdf_doc) - 1:
                current_page += 1
                render_page()
        
        # Create control buttons (top bar: zoom + pop-out only)
        ttk.Button(controls, text='🔍+', command=zoom_in, width=4).pack(side='left', padx=2)
        ttk.Button(controls, text='🔍-', command=zoom_out, width=4).pack(side='left', padx=2)
        ttk.Button(controls, text='Fit', command=zoom_fit, width=4).pack(side='left', padx=2)

        # Bottom controls bar: page navigation, centered below the canvas
        bottom_controls = tk.Frame(container)
        bottom_controls.pack(side='bottom', fill='x', padx=2, pady=2)
        nav_inner = tk.Frame(bottom_controls)
        nav_inner.pack(anchor='center')
        ttk.Button(nav_inner, text='◀', command=prev_page, width=3).pack(side='left', padx=2)
        ttk.Label(nav_inner, textvariable=page_var).pack(side='left', padx=5)
        ttk.Button(nav_inner, text='▶', command=next_page, width=3).pack(side='left', padx=2)

        # Pop-out: open this PDF in a separate Toplevel window with its own controls
        def pop_out():
            try:
                top = tk.Toplevel(widget.winfo_toplevel())
                top.title(title_text if title_text and title_text != 'PDF Viewer' else Path(file_path).name)
                top.geometry('900x800')
                # Host ttk.Label that mimics the embedded host's interface
                host = ttk.Label(top)
                host.pack(fill='both', expand=True)
                host.max_width = 900
                host.max_height = 800

                def _on_resize(event, _h=host):
                    try:
                        _h.max_width = max(100, event.width)
                        _h.max_height = max(100, event.height)
                    except Exception:
                        pass

                host.bind('<Configure>', _on_resize)
                # Reuse the same renderer to populate the popped-out window
                self._display_pdf_viewer(host, file_path)
                # Track to prevent GC and clean up on close
                if not hasattr(widget, '_pdf_popouts'):
                    widget._pdf_popouts = []
                widget._pdf_popouts.append(top)

                def _on_destroy(event, _t=top):
                    if event.widget is _t:
                        try:
                            widget._pdf_popouts.remove(_t)
                        except (ValueError, AttributeError):
                            pass

                top.bind('<Destroy>', _on_destroy)
            except Exception as e:
                print(f'Failed to open PDF pop-out window: {e}')

        # Pack pop-out on the right edge so it remains visible regardless of controls bar width
        ttk.Button(controls, text='⧉ Pop out', command=pop_out, width=12).pack(side='right', padx=4)
        ttk.Label(controls, textvariable=zoom_var).pack(side='left', padx=5)
        
        # Mouse wheel zoom
        def on_mouse_wheel(event):
            if event.state & 0x4:  # Ctrl key pressed
                if event.delta > 0:
                    zoom_in()
                else:
                    zoom_out()
                return 'break'
            else:
                # Normal scrolling
                if event.state & 0x1:  # Shift key pressed
                    pdf_canvas.xview_scroll(int(-1 * (event.delta / 120)), 'units')
                else:
                    pdf_canvas.yview_scroll(int(-1 * (event.delta / 120)), 'units')
        
        pdf_canvas.bind('<MouseWheel>', on_mouse_wheel)
        pdf_canvas.focus_set()
        
        # Initial render
        render_page()
        zoom_fit()  # Start with fit-to-widget zoom
        
        widget.configure(text='')

    def _load_pdf_titles(self, post_dir: Path) -> dict[str, str]:
        """Load PDF titles from pdftitles.txt file."""
        titles: dict[str, str] = {}
        try:
            titles_file = post_dir / 'pdftitles.txt'
            if titles_file.exists():
                with open(titles_file, 'r', encoding='utf-8') as f:
                    for line in f:
                        line = line.strip()
                        if ':' in line:
                            filename, title = line.split(':', 1)
                            titles[filename.strip()] = title.strip()
        except Exception as e:
            print(f'Failed to load PDF titles: {e}')
        return titles
