"""PDF rendering strategy for PyMOL."""

from __future__ import annotations
from pathlib import Path
from pymol.Qt import QtWidgets, QtGui, QtCore
import io

QLabel = QtWidgets.QLabel
QWidget = QtWidgets.QWidget
QVBoxLayout = QtWidgets.QVBoxLayout
QHBoxLayout = QtWidgets.QHBoxLayout
QPushButton = QtWidgets.QPushButton
QScrollArea = QtWidgets.QScrollArea
QFrame = QtWidgets.QFrame
QDialog = QtWidgets.QDialog
QPixmap = QtGui.QPixmap
QImage = QtGui.QImage
Qt = QtCore.Qt
QObject = QtCore.QObject
QEvent = QtCore.QEvent

try:
    import fitz  # PyMuPDF
    from PIL import Image
    import numpy as np
    PYMUPDF_AVAILABLE = True
except ImportError:
    PYMUPDF_AVAILABLE = False

from typing import TYPE_CHECKING
from .base import BaseStrategy
if TYPE_CHECKING:
    from ..output_service import OutputService


class PdfStrategy(BaseStrategy):
    """Strategy for rendering PDF files into QLabel widgets with zoom and paging."""
    
    def can_handle(self, widget, file_path: Path | None, post_dir: str) -> bool:
        if not isinstance(widget, QLabel) or not hasattr(widget, 'max_width') or file_path is None:
            return False
        return file_path.suffix.lower() == '.pdf' and file_path.exists() and PYMUPDF_AVAILABLE
    
    def render(self, service: 'OutputService', widget: QLabel, file_path: Path | None, post_dir: str) -> None:
        if file_path is None:
            return
        try:
            self._display_pdf_viewer(widget, file_path)
        except Exception as e:
            widget.setText(f'[PDF Error: {e}]')
    
    def _display_pdf_viewer(self, widget: QLabel, file_path: Path):
        """Display a zoomable PDF viewer in the widget."""
        # Clear existing content
        for child in widget.children():
            try:
                child.setParent(None)
            except:
                pass
        
        # Open PDF document
        pdf_doc = fitz.open(str(file_path))
        
        # Create main container with a safe resize hook (no parent event filters)
        class _Container(QWidget):
            def __init__(self, parent=None, on_resize=None):
                super().__init__(parent)
                self._on_resize = on_resize
            def resizeEvent(self, event):
                super().resizeEvent(event)
                cb = getattr(self, '_on_resize', None)
                if callable(cb):
                    try:
                        cb()
                    except Exception:
                        pass

        container = _Container(widget)
        layout = QVBoxLayout(container)
        layout.setContentsMargins(2, 2, 2, 2)
        
        # Determine title from pdftitles.txt
        post_dir = file_path.parent
        pdf_titles = self._load_pdf_titles(post_dir)
        file_name = file_path.name
        title_text = pdf_titles.get(file_name, 'PDF Viewer')
        
        # Create title label
        title_label = QLabel(title_text)
        title_label.setStyleSheet('font-size: 14px; font-weight: bold; color: darkblue; margin: 2px;')
        title_label.setAlignment(Qt.AlignmentFlag.AlignCenter)
        layout.addWidget(title_label)
        
        # Create control frame
        controls = QWidget()
        controls_layout = QHBoxLayout(controls)
        controls_layout.setContentsMargins(2, 2, 2, 2)
        layout.addWidget(controls)
        
        # Initialize viewer state
        current_page = [0]  # Use list for mutable reference
        zoom_level = [1.0]
        pdf_images = []  # Store rendered pages to prevent garbage collection
        
        # Create canvas for PDF display
        pdf_scroll = QScrollArea()
        pdf_scroll.setWidgetResizable(True)
        pdf_scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAsNeeded)
        pdf_scroll.setVerticalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAsNeeded)
        layout.addWidget(pdf_scroll)
        
        pdf_label = QLabel()
        pdf_label.setAlignment(Qt.AlignmentFlag.AlignCenter)
        pdf_label.setStyleSheet('background-color: white;')
        # Allow smooth scaling as a fallback when re-render isn't triggered yet
        pdf_label.setScaledContents(False)
        pdf_scroll.setWidget(pdf_label)
        
        # Control variables
        page_label = QLabel(f'1 / {len(pdf_doc)}')
        zoom_label = QLabel('100%')
        
        def render_page():
            """Render the current page at current zoom level."""
            if not (0 <= current_page[0] < len(pdf_doc)):
                return
                
            try:
                # Get page and render at zoom level
                page = pdf_doc[current_page[0]]
                mat = fitz.Matrix(zoom_level[0], zoom_level[0])
                pix = page.get_pixmap(matrix=mat)
                
                # Convert to PIL Image then to QPixmap
                img_data = pix.tobytes('ppm')
                pil_image = Image.open(io.BytesIO(img_data))
                
                # Convert PIL to QPixmap
                arr = np.array(pil_image)
                if len(arr.shape) == 3:
                    height, width, channel = arr.shape
                    bytes_per_line = 3 * width
                    qimage = QImage(arr.data, width, height, bytes_per_line, QImage.Format.Format_RGB888)
                    pixmap = QPixmap.fromImage(qimage)
                    
                    # Store reference to prevent garbage collection
                    pdf_images.append(pixmap)
                    if len(pdf_images) > 5:  # Keep only recent images
                        pdf_images.pop(0)
                    
                    # Display image
                    pdf_label.setPixmap(pixmap)
                    pdf_label.resize(pixmap.size())
                    
                    # Update scroll area geometry
                    pdf_scroll.updateGeometry()
                    
                    # Update status labels
                    page_label.setText(f'{current_page[0] + 1} / {len(pdf_doc)}')
                    zoom_label.setText(f'{int(zoom_level[0] * 100)}%')
                else:
                    pdf_label.setText('[Unsupported image format]')
                    
            except Exception as e:
                pdf_label.setText(f'[Error rendering page: {e}]')
        
        def zoom_in():
            zoom_level[0] = min(zoom_level[0] * 1.2, 5.0)
            render_page()
        
        def zoom_out():
            zoom_level[0] = max(zoom_level[0] / 1.2, 0.2)
            render_page()
        
        def zoom_fit():
            if len(pdf_doc) > 0:
                page = pdf_doc[current_page[0]]
                page_rect = page.rect
                
                # Calculate zoom to fit width (account for title and controls)
                # Prefer live sizes from container when available; fall back to max_* from builder
                try:
                    avail_w = container.width() if container.width() else widget.max_width
                    avail_h = container.height() if container.height() else widget.max_height
                except Exception:
                    avail_w, avail_h = widget.max_width, widget.max_height
                available_width = max(100, int(avail_w) - 16)
                available_height = max(100, int(avail_h) - 110)
                
                width_scale = available_width / page_rect.width
                height_scale = available_height / page_rect.height
                zoom_level[0] = min(width_scale, height_scale, 2.0)
                zoom_level[0] = max(zoom_level[0], 0.1)  # Ensure minimum
                render_page()
        
        def prev_page():
            if current_page[0] > 0:
                current_page[0] -= 1
                render_page()
        
        def next_page():
            if current_page[0] < len(pdf_doc) - 1:
                current_page[0] += 1
                render_page()
        
        # Create control buttons (top bar: zoom + pop-out only)
        zoom_in_btn = QPushButton('🔍+')
        zoom_in_btn.setFixedWidth(40)
        zoom_in_btn.clicked.connect(zoom_in)
        controls_layout.addWidget(zoom_in_btn)

        zoom_out_btn = QPushButton('🔍-')
        zoom_out_btn.setFixedWidth(40)
        zoom_out_btn.clicked.connect(zoom_out)
        controls_layout.addWidget(zoom_out_btn)

        fit_btn = QPushButton('Fit')
        fit_btn.setFixedWidth(40)
        fit_btn.clicked.connect(zoom_fit)
        controls_layout.addWidget(fit_btn)

        # Pop-out button: opens this PDF in a separate, independent window
        class _PopoutHost(QLabel):
            """QLabel host that mimics the embedded host's max_width/max_height interface."""
            def __init__(self, parent=None, w0=900, h0=800):
                super().__init__(parent)
                self.max_width = w0
                self.max_height = h0

            def resizeEvent(self, event):
                super().resizeEvent(event)
                try:
                    self.max_width = max(100, self.width())
                    self.max_height = max(100, self.height())
                except Exception:
                    pass

        def pop_out():
            try:
                dlg = QDialog(widget.window())
                dlg.setWindowFlag(Qt.WindowType.Window, True)
                dlg.setWindowTitle(title_text if title_text and title_text != 'PDF Viewer' else file_path.name)
                dlg.resize(900, 800)
                dlg_layout = QVBoxLayout(dlg)
                dlg_layout.setContentsMargins(0, 0, 0, 0)
                host = _PopoutHost(dlg, 900, 800)
                dlg_layout.addWidget(host)
                # Reuse the same renderer to populate the popped-out window
                self._display_pdf_viewer(host, file_path)
                # Track to prevent garbage collection while the dialog lives
                if not hasattr(widget, '_pdf_popouts'):
                    widget._pdf_popouts = []
                widget._pdf_popouts.append(dlg)

                def _on_finished(_result, _dlg=dlg):
                    try:
                        widget._pdf_popouts.remove(_dlg)
                    except (ValueError, AttributeError):
                        pass

                dlg.finished.connect(_on_finished)
                dlg.show()
            except Exception as e:
                print(f'Failed to open PDF pop-out window: {e}')

        pop_out_btn = QPushButton('⧉ Pop out')
        pop_out_btn.setMinimumWidth(110)
        pop_out_btn.setToolTip('Open this PDF in a separate window')
        pop_out_btn.clicked.connect(pop_out)

        controls_layout.addWidget(zoom_label)
        controls_layout.addStretch()
        controls_layout.addWidget(pop_out_btn)

        # Bottom controls: page navigation, centered below the scroll area
        bottom_controls = QWidget()
        bottom_layout = QHBoxLayout(bottom_controls)
        bottom_layout.setContentsMargins(2, 2, 2, 2)
        bottom_layout.addStretch()
        prev_btn = QPushButton('◀')
        prev_btn.setFixedWidth(30)
        prev_btn.clicked.connect(prev_page)
        bottom_layout.addWidget(prev_btn)
        bottom_layout.addWidget(page_label)
        next_btn = QPushButton('▶')
        next_btn.setFixedWidth(30)
        next_btn.clicked.connect(next_page)
        bottom_layout.addWidget(next_btn)
        bottom_layout.addStretch()
        layout.addWidget(bottom_controls)
        
        # Set up container geometry
        container.setGeometry(0, 0, widget.max_width, widget.max_height)
        container.show()
        
        # Initial render with proper fit
        # Attach resize callback after zoom_fit is defined, so container resize refits content
        try:
            container._on_resize = zoom_fit
        except Exception:
            pass
        zoom_fit()  # Calculate optimal zoom first (will render)

        # Also respond to parent (placeholder QLabel) resizes by syncing container size and refitting
        class _ParentResizeFilter(QObject):
            def eventFilter(self, obj, event):
                if event.type() == QEvent.Type.Resize:
                    try:
                        container.setGeometry(0, 0, widget.width(), widget.height())
                    except Exception:
                        pass
                    try:
                        zoom_fit()
                    except Exception:
                        pass
                return False

        try:
            rf = _ParentResizeFilter()
            widget.installEventFilter(rf)
            setattr(container, '_parent_resize_filter', rf)  # keep ref to avoid GC
        except Exception:
            pass
    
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
