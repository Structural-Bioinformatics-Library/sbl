"""
PyMOL Integrated Plugin GUI

Uses pymol.Qt for Qt bindings to ensure compatibility with PyMOL's Qt environment.
This plugin is registered via addmenuitemqt in __init__.py.
"""
from __future__ import annotations
import sys
import os

# Use pymol.Qt for Qt bindings (provides PyQt5/PyQt6 compatibility layer)
from pymol.Qt import QtWidgets, QtGui, QtCore

# Import Qt classes through the pymol.Qt modules
QApplication = QtWidgets.QApplication
QDialog = QtWidgets.QDialog
QScrollArea = QtWidgets.QScrollArea
QWidget = QtWidgets.QWidget
QMessageBox = QtWidgets.QMessageBox
QVBoxLayout = QtWidgets.QVBoxLayout
QHBoxLayout = QtWidgets.QHBoxLayout
QFont = QtGui.QFont
QResizeEvent = QtGui.QResizeEvent
Qt = QtCore.Qt

# Ensure this directory is importable so we can import local 'mvp' package
HERE = os.path.dirname(os.path.abspath(__file__))
if HERE and HERE not in sys.path:
    sys.path.insert(0, HERE)

# Import the local mvp package ABSOLUTELY
from mvp.config import PyMolConfig
from mvp.services.file_service import FileService
from mvp.services.notify_service import NotifyService
from mvp.services.output_service import OutputService
from mvp.services.pymol_service import PyMolService
from mvp.services.cmd_service import CmdService
from mvp.presenter import Presenter
from mvp.ui.widget_builders import WidgetBuilder

# Plugin title (used for menu registration and window title)
PLUGIN_TITLE = "SBL Plugin"

# Global dialog reference to prevent garbage collection
_dialog = None


class ResizableScrollArea(QScrollArea):
    """Scrollable area with proportional widget resizing."""
    
    def __init__(self, parent=None):
        super().__init__(parent)
        self.widgets_data = []
        self.orig_win_width = None
        self.orig_win_height = None
    
    def resizeEvent(self, event: QResizeEvent):
        super().resizeEvent(event)
        if self.orig_win_width is None or self.orig_win_height is None:
            return
        
        # Calculate scale factors
        new_width = event.size().width()
        new_height = event.size().height()
        scale_x = new_width / self.orig_win_width
        scale_y = new_height / self.orig_win_height
        
        # Resize all tracked widgets proportionally
        for data in self.widgets_data:
            widget = data['widget']
            new_x = int(data['orig_x'] * scale_x)
            new_y = int(data['orig_y'] * scale_y)
            new_w = int(data['orig_width'] * scale_x)
            new_h = int(data['orig_height'] * scale_y)
            widget.setGeometry(new_x, new_y, new_w, new_h)
            # If widget tracks max dimensions (e.g., image QLabel), keep them in sync
            try:
                if hasattr(widget, 'max_width'):
                    widget.max_width = new_w
                if hasattr(widget, 'max_height'):
                    widget.max_height = new_h
            except Exception:
                pass


class PluginDialog(QDialog):
    """Main dialog window for PyMOL integrated plugin.
    
    Uses QDialog instead of QMainWindow for better integration with PyMOL.
    """
    
    def __init__(self, parent=None):
        super().__init__(parent)
        self.config = PyMolConfig.discover()
        # Services
        self.file_service = FileService()
        self.notify_service = NotifyService()
        self.output_service = OutputService()
        self.pymol_service = PyMolService()
        self.cmd_service = CmdService()
        
        self.builder = WidgetBuilder()
        self.presenter: Presenter | None = None  # Will be set after widgets built
        
        self.setup_ui()
    
    def setup_ui(self):
        """Initialize the dialog window and build all widgets."""
        # Window setup
        self.setWindowTitle(self.config.window_title)
        w, h = map(int, self.config.window_geometry.split('x'))
        self.resize(w, h)
        
        # Main layout for QDialog
        main_layout = QVBoxLayout(self)
        main_layout.setContentsMargins(0, 0, 0, 0)
        
        # Create main scrollable area
        self.scroll_area = ResizableScrollArea(self)
        main_layout.addWidget(self.scroll_area)
        self.scroll_area.setWidgetResizable(True)
        
        # Content frame
        self.main_frame = QWidget()
        self.scroll_area.setWidget(self.main_frame)
        self.main_frame.setMinimumSize(w, h)
        
        # Store original dimensions
        self.scroll_area.orig_win_width = w
        self.scroll_area.orig_win_height = h
        
        # Mono font for text outputs
        mono_font = QFont('Courier', 10)
        
        # Build widgets (callbacks wired via presenter)
        # Build presenter (MVP) with this window as ViewPort
        self.presenter = Presenter(
            config=self.config,
            files=self.file_service,
            pymol=self.pymol_service,
            notify=self.notify_service,
            view=self,
        )
        
        # Build input widgets
        self.builder.build_input_widgets(
            parent_frame=self.main_frame,
            on_select_file=self.select_file,
            on_load_file=self.load_file_to_viewer,
            on_select_dir=self.select_directory,
            on_run=self.run_command,
            on_update=self.update_analysis,
        )
        
        # Build output widgets
        output_widgets = self.builder.build_output_widgets(
            parent_frame=self.main_frame,
            mono_font=mono_font,
        )
        
        # Register resizable widgets for proportional scaling
        self.scroll_area.widgets_data = self.builder.resizable_widgets
        
        # Store vars in presenter for command building
        self.presenter.vars = self.builder.vars

    # --- ViewPort implementation ---
    def refresh_outputs(self, post_dir):
        """Refresh output widgets using OutputService (called by Presenter)."""
        try:
            self.output_service.refresh(self.builder.output_widgets, post_dir)
        except Exception as e:
            self.notify_service.show_warning('Refresh Outputs', f'Failed to refresh outputs: {e}', parent=self)

    # --- UI event handlers wired in WidgetBuilder ---
    def _get_var_widget(self, key: str):
        if key in self.builder.vars:
            return self.builder.vars[key]
        self.notify_service.show_warning('Missing Field', f'Unknown variable key: {key}', parent=self)
        return None

    def select_file(self, var_key: str):
        w = self._get_var_widget(var_key)
        if w is None:
            return
        path = self.file_service.select_file(self)
        if path:
            try:
                w.setText(path)
            except Exception:
                pass

    def load_file_to_viewer(self, var_key: str):
        w = self._get_var_widget(var_key)
        if w is None:
            return
        try:
            path = w.text().strip()
        except Exception:
            path = ''
        if not path:
            self.notify_service.show_warning('Load File', 'No file selected to load.', parent=self)
            return
        self.pymol_service.load_file_to_viewer(path)

    def select_directory(self, var_key: str):
        w = self._get_var_widget(var_key)
        if w is None:
            return
        path = self.file_service.select_directory(self)
        if path:
            try:
                w.setText(path)
            except Exception:
                pass

    def run_command(self):
        if not self.presenter:
            return
        exe_name = self.config.exe_name
        post_script = self.config.post_script
        input_file = ''
        # Try to find primary filename var used by builder
        try:
            if 'filename_0' in self.builder.vars:
                input_file = self.builder.vars['filename_0'].text().strip()
            elif 'ifile_0' in self.builder.vars:
                input_file = self.builder.vars['ifile_0'].text().strip()
        except Exception:
            input_file = ''

        try:
            result = self.cmd_service.run_main_and_maybe_post(
                exe_name=exe_name,
                vars_dict=self.builder.vars,
                post_script=post_script,
                input_file=input_file,
            )
        except Exception as e:
            self.notify_service.show_error('Run Error', f'Failed to run command: {e}', parent=self)
            return

        # Show any stderr as a warning
        try:
            if result.get('result') and result['result'].stderr:
                # self.notify_service.show_warning('Command stderr', result['result'].stderr, parent=self)
                print('Command stderr:', result['result'].stderr)
        except Exception:
            pass

        # If post_dir exists, trigger presenter callback
        post_dir = result.get('post_dir')
        if post_dir:
            self.presenter.on_post_complete(post_dir)

    def update_analysis(self):
        """Run post-analysis update with collected update_* variables and refresh outputs."""
        if not self.presenter:
            return
        post_script = self.config.post_script
        if not post_script:
            self.notify_service.show_warning('Update Analysis', 'No post-analysis script is configured.', parent=self)
            return
        try:
            result = self.cmd_service.run_update(post_script=post_script, vars_dict=self.builder.vars)
        except FileNotFoundError:
            self.notify_service.show_warning('Update Analysis', 'No analysis output found. Please run the main analysis first.', parent=self)
            return
        except Exception as e:
            self.notify_service.show_error('Update Analysis Error', f'Error running update analysis: {e}', parent=self)
            return

        try:
            if result.get('result') and result['result'].stderr:
                self.notify_service.show_warning('Update stderr', result['result'].stderr, parent=self)
        except Exception:
            pass

        post_dir = result.get('post_dir')
        if post_dir:
            # Refresh outputs via Presenter flow
            self.presenter.on_post_complete(post_dir)
    
    def closeEvent(self, event):
        """Handle dialog close event - just accept without confirmation for plugin."""
        event.accept()


def show_plugin_gui():
    """Launch the plugin GUI from PyMOL menu.
    
    This function is called by PyMOL when the user clicks the plugin menu item.
    It creates a singleton dialog that persists across menu clicks.
    """
    global _dialog
    
    if _dialog is None:
        _dialog = PluginDialog()
    
    _dialog.show()
    _dialog.raise_()
    _dialog.activateWindow()


def main():
    """Entry point for standalone testing outside PyMOL."""
    app = QApplication.instance()
    if app is None:
        app = QApplication(sys.argv)
    
    dialog = PluginDialog()
    dialog.show()
    
    # Only start event loop if we created the app
    if not hasattr(app, '_pymol_main_loop'):
        sys.exit(app.exec())


if __name__ == "__main__":
    main()
