"""Image rendering strategy for PyMOL."""

from __future__ import annotations
from pathlib import Path
from pymol.Qt import QtWidgets, QtGui, QtCore

QLabel = QtWidgets.QLabel
QWidget = QtWidgets.QWidget
QHBoxLayout = QtWidgets.QHBoxLayout
QVBoxLayout = QtWidgets.QVBoxLayout
QPushButton = QtWidgets.QPushButton
QSizePolicy = QtWidgets.QSizePolicy
QPixmap = QtGui.QPixmap
Qt = QtCore.Qt
QObject = QtCore.QObject
QEvent = QtCore.QEvent

from typing import TYPE_CHECKING
from .base import BaseStrategy
if TYPE_CHECKING:
    from ..output_service import OutputService


class ImageStrategy(BaseStrategy):
    """Strategy for rendering PNG/JPEG images into QLabel widgets."""
    
    def can_handle(self, widget, file_path: Path | None, post_dir: str) -> bool:
        if not isinstance(widget, QLabel) or not hasattr(widget, 'max_width') or file_path is None:
            return False
        return file_path.suffix.lower() in ['.png', '.jpg', '.jpeg'] and file_path.exists()
    
    def render(self, service: 'OutputService', widget: QLabel, file_path: Path | None, post_dir: str) -> None:
        if file_path is None:
            return
        try:
            # If a sibling .dat exists for .png, render histogram with toolbar instead
            if file_path.suffix.lower() == '.png':
                dat_path = file_path.with_suffix('.dat')
                if dat_path.exists():
                    self._display_histogram(widget, dat_path)
                    return

            pixmap = QPixmap(str(file_path))
            if pixmap.isNull():
                widget.setText(f'[Failed to load image: {file_path.name}]')
                return

            # Store base pixmap and zoom state on the widget
            setattr(widget, '_base_pixmap', pixmap)
            if not hasattr(widget, '_zoom_scale'):
                setattr(widget, '_zoom_scale', 1.0)

            def apply_scale():
                base: QPixmap = getattr(widget, '_base_pixmap')
                scale: float = float(getattr(widget, '_zoom_scale', 1.0))
                # Use current widget size for responsiveness; fall back to max_* if missing
                cur_w = getattr(widget, 'width')() if hasattr(widget, 'width') else getattr(widget, 'max_width', 0) or 0
                cur_h = getattr(widget, 'height')() if hasattr(widget, 'height') else getattr(widget, 'max_height', 0) or 0
                base_w = getattr(widget, 'max_width', cur_w) or cur_w
                base_h = getattr(widget, 'max_height', cur_h) or cur_h
                target_w = max(1, int((cur_w or base_w) * scale))
                target_h = max(1, int((cur_h or base_h) * scale))
                scaled = base.scaled(
                    target_w,
                    target_h,
                    Qt.AspectRatioMode.KeepAspectRatio,
                    Qt.TransformationMode.SmoothTransformation,
                )
                widget.setPixmap(scaled)
                widget.setText('')

            # Install a lightweight resize event filter to re-apply scaling on container resize
            if not hasattr(widget, '_resize_filter_installed'):
                class _ResizeFilter(QObject):
                    def __init__(self, apply_cb):
                        super().__init__()
                        self._apply_cb = apply_cb

                    def eventFilter(self, obj, ev):
                        try:
                            if ev.type() == QEvent.Type.Resize:
                                self._apply_cb()
                        except Exception:
                            pass
                        return False

                try:
                    _f = _ResizeFilter(apply_scale)
                    widget.installEventFilter(_f)
                    setattr(widget, '_resize_filter', _f)  # keep ref
                    setattr(widget, '_resize_filter_installed', True)
                except Exception:
                    pass

            # Setup optional zoom controls overlay
            if getattr(widget, 'enable_zoom', False) and not hasattr(widget, '_zoom_controls_ready'):
                ctrl = QWidget(widget)
                ctrl.setObjectName('zoomPanel')
                lay = QHBoxLayout(ctrl)
                lay.setContentsMargins(4, 4, 4, 4)
                lay.setSpacing(4)
                btn_minus = QPushButton('−', ctrl)
                btn_plus = QPushButton('+', ctrl)
                btn_reset = QPushButton('Reset', ctrl)
                for b in (btn_minus, btn_plus, btn_reset):
                    b.setFixedHeight(24)
                lay.addWidget(btn_minus)
                lay.addWidget(btn_plus)
                lay.addWidget(btn_reset)

                # Place panel at top-right using a simple layout on the label
                if widget.layout() is None:
                    overlay = QHBoxLayout(widget)
                    overlay.setContentsMargins(0, 0, 0, 0)
                    overlay.addStretch(1)
                    overlay.addWidget(ctrl, 0, Qt.AlignmentFlag.AlignTop | Qt.AlignmentFlag.AlignRight)
                else:
                    widget.layout().addWidget(ctrl, 0, Qt.AlignmentFlag.AlignTop | Qt.AlignmentFlag.AlignRight)

                def zoom(delta: float):
                    s = float(getattr(widget, '_zoom_scale', 1.0))
                    s = max(0.2, min(5.0, s + delta))
                    setattr(widget, '_zoom_scale', s)
                    apply_scale()

                btn_minus.clicked.connect(lambda: zoom(-0.2))
                btn_plus.clicked.connect(lambda: zoom(+0.2))
                btn_reset.clicked.connect(lambda: (setattr(widget, '_zoom_scale', 1.0), apply_scale()))

                setattr(widget, '_zoom_controls_ready', True)

            # Finally apply current scale
            apply_scale()
        except Exception as e:
            widget.setText(f'[Image Error: {e}]')

    def _display_histogram(self, widget: QLabel, dat_path: Path) -> None:
        """Display histogram using matplotlib with a toolbar, matching the original GUI behavior."""
        # Clear any previous children/content
        for child in widget.children():
            try:
                child.setParent(None)
            except Exception:
                pass

        # Try Matplotlib backends compatible with PyQt6
        try:
            from matplotlib.figure import Figure
            try:
                from matplotlib.backends.backend_qtagg import (
                    FigureCanvasQTAgg as FigureCanvas,
                    NavigationToolbar2QT as NavigationToolbar,
                )
            except Exception:
                from matplotlib.backends.backend_qt5agg import (
                    FigureCanvasQTAgg as FigureCanvas,
                    NavigationToolbar2QT as NavigationToolbar,
                )

            # Parse .dat: first line after '#' has "xlabel, ylabel"; subsequent lines are numeric values
            lines = dat_path.read_text(encoding='utf-8', errors='ignore').splitlines()
            first_line = lines[0].lstrip('#').strip() if lines else ''
            if ',' in first_line:
                xlabel, ylabel = [s.strip() for s in first_line.split(',', 1)]
            else:
                xlabel, ylabel = first_line, 'Frequency'
            values = []
            for l in lines[1:]:
                l = l.strip()
                if not l:
                    continue
                try:
                    values.append(float(l))
                except Exception:
                    continue

            # Build container and layout inside the QLabel
            container = QWidget(widget)
            container.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Expanding)
            vlay = QVBoxLayout(container)
            vlay.setContentsMargins(5, 5, 5, 5)
            vlay.setSpacing(4)

            fig = Figure(figsize=(6, 4), tight_layout=True)
            canvas = FigureCanvas(fig)
            canvas.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Expanding)
            toolbar = NavigationToolbar(canvas, widget)
            vlay.addWidget(toolbar)
            vlay.addWidget(canvas)

            ax = fig.add_subplot(111)
            # bins='auto' to mimic original; edgecolor for clarity
            ax.hist(values, bins='auto', edgecolor='black')
            ax.set_xlabel(xlabel)
            ax.set_ylabel(ylabel)
            canvas.draw()

            # Fit container into available area and keep it responsive on resize
            try:
                w = widget.width() if hasattr(widget, 'width') else int(getattr(widget, 'max_width', 0) or 0)
                h = widget.height() if hasattr(widget, 'height') else int(getattr(widget, 'max_height', 0) or 0)
                container.setGeometry(0, 0, int(w), int(h))
            except Exception:
                pass
            container.show()

            # Store references to prevent GC
            setattr(widget, '_hist_container', container)
            setattr(widget, '_hist_canvas', canvas)

            # Install a resize filter once to keep histogram responsive
            if not hasattr(widget, '_hist_resize_filter_installed'):
                class _HistResizeFilter(QObject):
                    def __init__(self, container_w: QWidget, canvas_w):
                        super().__init__()
                        self._container = container_w
                        self._canvas = canvas_w

                    def eventFilter(self, obj, ev):
                        try:
                            if ev.type() == QEvent.Type.Resize:
                                w = obj.width()
                                h = obj.height()
                                self._container.setGeometry(0, 0, int(w), int(h))
                                try:
                                    # Ask matplotlib to redraw at new size
                                    self._canvas.draw_idle()
                                except Exception:
                                    pass
                        except Exception:
                            pass
                        return False

                try:
                    _f = _HistResizeFilter(container, canvas)
                    widget.installEventFilter(_f)
                    setattr(widget, '_hist_resize_filter', _f)
                    setattr(widget, '_hist_resize_filter_installed', True)
                except Exception:
                    pass

            widget.setText('')
        except Exception as e:
            widget.setText(f'[Histogram Error: {e}]')
