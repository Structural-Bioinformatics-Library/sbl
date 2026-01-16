"""HTML rendering strategy for PyMOL."""

from __future__ import annotations
from pathlib import Path
from pymol.Qt import QtWidgets, QtCore

QWidget = QtWidgets.QWidget
QVBoxLayout = QtWidgets.QVBoxLayout
QLabel = QtWidgets.QLabel
QTabWidget = QtWidgets.QTabWidget
QTextBrowser = QtWidgets.QTextBrowser
QUrl = QtCore.QUrl

try:
    from pymol.Qt import QtWebEngineWidgets
    QWebEngineView = QtWebEngineWidgets.QWebEngineView
    WEB_ENGINE_AVAILABLE = True
except Exception:
    WEB_ENGINE_AVAILABLE = False

from typing import TYPE_CHECKING
from .base import BaseStrategy
if TYPE_CHECKING:
    from ..output_service import OutputService


class HtmlStrategy(BaseStrategy):
    """Strategy for rendering HTML files into QWidget containers."""
    
    def can_handle(self, widget, file_path: Path | None, post_dir: str) -> bool:
        # Check if widget has html view marker
        if not isinstance(widget, QWidget) or not getattr(widget, 'is_html_view', False):
            return False
        
        # Check for single file or glob pattern
        has_single = hasattr(widget, 'file_path') and getattr(widget, 'file_path', None)
        has_glob = hasattr(widget, 'files_glob') and getattr(widget, 'files_glob', None)
        
        return has_single or has_glob
    
    def render(self, service: 'OutputService', widget: QWidget, file_path: Path | None, post_dir: str) -> None:
        try:
            # Clear existing content
            self._clear_children(widget)
            
            # Handle glob pattern for multiple HTML files
            if hasattr(widget, 'files_glob') and widget.files_glob:
                import glob as _glob
                pattern = str(Path(post_dir) / widget.files_glob)
                matches = [Path(p) for p in sorted(_glob.glob(pattern))]
                if matches:
                    self._display_html_notebook(widget, matches)
                else:
                    layout = QVBoxLayout(widget)
                    layout.addWidget(QLabel(f'No HTML files found matching: {widget.files_glob}'))
            
            # Handle single HTML file
            elif file_path and file_path.suffix.lower() in ('.html', '.htm') and file_path.exists():
                self._display_html_viewer(widget, file_path)
            else:
                layout = QVBoxLayout(widget)
                expected = file_path or getattr(widget, 'files_glob', '')
                layout.addWidget(QLabel(f'No HTML to display. Expected: {expected}'))
        except Exception as e:
            self._clear_children(widget)
            layout = QVBoxLayout(widget)
            layout.addWidget(QLabel(f'[HTML View Error: {e}]'))
    
    def _clear_children(self, widget: QWidget):
        """Clear all child widgets."""
        for child in widget.children():
            try:
                child.setParent(None)
            except:
                pass
    
    def _display_html_viewer(self, widget: QWidget, html_file: Path):
        """Render a single HTML file inside the given container."""
        layout = QVBoxLayout(widget)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(0)
        try:
            if WEB_ENGINE_AVAILABLE:
                view = QWebEngineView(widget)
                view.load(QUrl.fromLocalFile(str(html_file)))
                layout.addWidget(view)
            else:
                browser = QTextBrowser(widget)
                browser.setSource(QUrl.fromLocalFile(str(html_file)))
                layout.addWidget(browser)
        except Exception as e:
            lbl = QLabel(f'[HTML Error: {e}]', widget)
            layout.addWidget(lbl)
    
    def _display_html_notebook(self, widget: QWidget, html_files: list[Path]):
        """Render multiple HTML files as tabs."""
        if not html_files:
            layout = QVBoxLayout(widget)
            layout.addWidget(QLabel('No HTML files found'))
            return
        
        layout = QVBoxLayout(widget)
        layout.setContentsMargins(0, 0, 0, 0)
        nb = QTabWidget(widget)
        layout.addWidget(nb)
        
        for f in html_files:
            tab = QWidget()
            tab_layout = QVBoxLayout(tab)
            tab_layout.setContentsMargins(0, 0, 0, 0)
            tab_layout.setSpacing(0)
            try:
                if WEB_ENGINE_AVAILABLE:
                    view = QWebEngineView(tab)
                    view.load(QUrl.fromLocalFile(str(f)))
                    tab_layout.addWidget(view)
                else:
                    browser = QTextBrowser(tab)
                    browser.setSource(QUrl.fromLocalFile(str(f)))
                    tab_layout.addWidget(browser)
            except Exception as e:
                tab_layout.addWidget(QLabel(f'[HTML Error: {e}]', tab))
            nb.addTab(tab, f.name[:20])
