"""
PyMOL Integrated Plugin GUI

Uses pymol.Qt for Qt bindings to ensure compatibility with PyMOL's Qt environment.
This plugin is registered via addmenuitemqt in __init__.py.
"""
from __future__ import annotations
import sys
import os
import webbrowser
from pathlib import Path

# Use pymol.Qt for Qt bindings (provides PyQt5/PyQt6 compatibility layer)
from pymol.Qt import QtWidgets, QtGui, QtCore

# Import Qt classes through the pymol.Qt modules
QApplication = QtWidgets.QApplication
QDialog = QtWidgets.QDialog
QScrollArea = QtWidgets.QScrollArea
QWidget = QtWidgets.QWidget
QMessageBox = QtWidgets.QMessageBox
QInputDialog = QtWidgets.QInputDialog
QVBoxLayout = QtWidgets.QVBoxLayout
QHBoxLayout = QtWidgets.QHBoxLayout
QFont = QtGui.QFont
QResizeEvent = QtGui.QResizeEvent
Qt = QtCore.Qt

# Import the local mvp package using relative imports
from .mvp.config import PyMolConfig
from .mvp.services.file_service import FileService
from .mvp.services.notify_service import NotifyService
from .mvp.services.output_service import OutputService
from .mvp.services.pymol_service import PyMolService, StructureInputDeclined
from .mvp.services.cmd_service import CmdService
from .mvp.services.background_runner import BackgroundRunner
from .mvp.presenter import Presenter
from .mvp.ui.widget_builders import WidgetBuilder

# Keep the exported title consistent with the generated window configuration.
PLUGIN_TITLE = PyMolConfig.discover().window_title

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
        # Runs happen in a worker thread so that PyMOL stays responsive
        self.runner = BackgroundRunner(self)
        self.runner.finished.connect(self._on_job_finished)
        self._run_button_texts: dict = {}
        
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
            on_select_viewer_model=self.select_viewer_model,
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

        # If there is a single structure input and a single open structure, pre-fill it
        self._autofill_single_structure_from_viewer()

        self._add_feedback_footer(main_layout)

    def _add_feedback_footer(self, main_layout: QVBoxLayout) -> None:
        """Add an unobtrusive footer link when a feedback URL is configured."""
        feedback_url = (getattr(self.config, 'feedback_url', '') or '').strip()
        if not feedback_url:
            return
        footer = QWidget(self)
        footer_layout = QHBoxLayout(footer)
        footer_layout.setContentsMargins(8, 2, 10, 4)
        footer_layout.addStretch(1)
        feedback_btn = QtWidgets.QPushButton('Feedback / Report a bug \u2197', footer)
        feedback_btn.setFlat(True)
        cursor_shape = (
            Qt.PointingHandCursor
            if hasattr(Qt, 'PointingHandCursor')
            else Qt.CursorShape.PointingHandCursor
        )
        feedback_btn.setCursor(QtGui.QCursor(cursor_shape))
        feedback_btn.setStyleSheet(
            'QPushButton { color: #1a73e8; border: none; padding: 2px 4px; font-size: 11px; }'
            'QPushButton:hover { text-decoration: underline; }'
        )
        feedback_btn.setToolTip('Open the feedback form in your browser')
        feedback_btn.clicked.connect(self._open_feedback_url)
        footer_layout.addWidget(feedback_btn)
        main_layout.setSpacing(0)
        main_layout.addWidget(footer)
        # The window grows by the footer: the scroll area keeps the designed size (widget scale 1)
        self.resize(self.width(), self.height() + footer.sizeHint().height())

    def _open_feedback_url(self) -> None:
        url = (getattr(self.config, 'feedback_url', '') or '').strip()
        if not url:
            return
        opened = False
        try:
            opened = bool(QtGui.QDesktopServices.openUrl(QtCore.QUrl(url)))
        except Exception:
            opened = False
        if not opened:
            webbrowser.open(url)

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

    def _autofill_single_structure_from_viewer(self) -> None:
        """Auto-fill when the plugin has one structure field and PyMOL has one open structure."""
        structure_keys = [
            k for k, t in getattr(self.builder, 'entry_types', {}).items()
            if t == 'isInputStructure'
        ]
        if len(structure_keys) != 1:
            return
        w = self.builder.vars.get(structure_keys[0])
        if w is None:
            return
        try:
            if w.text().strip():
                return
        except Exception:
            return
        try:
            structures = self.pymol_service.list_open_structures()
        except Exception:
            return
        if len(structures) != 1:
            return
        try:
            exported = self.pymol_service.export_structure(structures[0])
            w.setText(str(exported))
            print(f"{self.config.window_title}: pre-filled {structures[0]['label']}")
        except Exception as e:
            print(f'Warning: failed to pre-fill PyMOL structure: {e}')

    def select_viewer_model(self, var_key: str):
        w = self._get_var_widget(var_key)
        if w is None:
            return
        structures = self.pymol_service.list_open_structures()
        if not structures:
            self.notify_service.show_info(
                'From PyMOL',
                'No molecular structure is currently loaded in PyMOL.\n'
                'Load or Fetch a structure first, or use "Select file".',
                parent=self,
            )
            return
        if len(structures) == 1:
            chosen = structures[0]
        else:
            labels = [s['label'] for s in structures]
            selected, ok = QInputDialog.getItem(
                self,
                'Select PyMOL Structure',
                'Choose a loaded structure:',
                labels,
                0,
                False,
            )
            if not ok or not selected:
                return
            chosen = next((s for s in structures if s['label'] == selected), structures[0])
        try:
            exported = self.pymol_service.export_structure(chosen)
            w.setText(str(exported))
            print(f"{self.config.window_title}: using {chosen['label']} -> {exported}")
        except Exception as e:
            self.notify_service.show_warning(
                'From PyMOL',
                f"Failed to export structure {chosen['label']}:\n{e}",
                parent=self,
            )

    def _structure_run_dir(self) -> Path | None:
        """The folder the executable runs in, where it finds relative input paths."""
        try:
            return self.cmd_service.detect_run_cwd(self.builder.vars)
        except Exception:
            return None

    def _confirm_structure_input(self, key: str, value: str, replacement: str) -> bool:
        return self.notify_service.ask_yes_no(
            'From PyMOL', f'The {key} input "{value}" is not a file.\n\nRun with {replacement}?', parent=self)

    def _refresh_viewer_exports(self) -> bool:
        """Resolve structure inputs (refresh staged exports, match loaded objects, or fetch by ID).

        Inputs that are not files are replaced by a loaded object or a fetched structure only after
        the user agrees. Returns False when the user declines, or (after a warning) when an object
        cannot be exported or a fetch fails.
        """
        run_dir = self._structure_run_dir()
        for key, entry_type in getattr(self.builder, 'entry_types', {}).items():
            w = self.builder.vars.get(key)
            if entry_type != 'isInputStructure' or w is None:
                continue
            path = w.text().strip()
            if not path:
                continue
            try:
                resolved = self.pymol_service.resolve_structure_input(
                    path, base_dir=run_dir,
                    confirm=lambda value, replacement, key=key: self._confirm_structure_input(key, value, replacement))
            except StructureInputDeclined:
                return False
            except Exception as e:
                self.notify_service.show_warning(
                    'From PyMOL', f'Failed to resolve PyMOL structure for {key} ({path}):\n{e}', parent=self)
                return False
            if resolved is not None and str(resolved) != path:
                w.setText(str(resolved))
                print(f'{self.config.window_title}: using {resolved}')
        return True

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
        is_structure = getattr(self.builder, 'entry_types', {}).get(var_key) == 'isInputStructure'
        run_dir = self._structure_run_dir() if is_structure else None
        if run_dir is not None and not Path(path).expanduser().is_file() and (run_dir / path).is_file():
            path = str(run_dir / path)  # the file the executable reads
        if is_structure and not Path(path).expanduser().is_file():
            matched = self.pymol_service.find_open_structure(path)
            if matched is not None:
                try:
                    exported = self.pymol_service.export_structure(matched)
                    w.setText(str(exported))
                    print(f"{self.config.window_title}: already loaded ({matched['label']}) -> {exported}")
                except Exception as e:
                    self.notify_service.show_warning('Load Structure', f"Failed to export {matched['label']}:\n{e}", parent=self)
                return
            try:
                resolved = self.pymol_service.resolve_structure_input(path, allow_fetch=True, hide_fetched=False)
            except Exception as e:
                self.notify_service.show_warning('Fetch Structure', f'Failed to fetch "{path}" in PyMOL:\n{e}', parent=self)
                return
            if resolved is not None:
                w.setText(str(resolved))
                print(f'{self.config.window_title}: fetched {path} -> {resolved}')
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

    # --- background runs -----------------------------------------------------
    def _status(self, message: str | None) -> None:
        """Show progress in the dialog title (None restores it)."""
        self.setWindowTitle(self.config.window_title + (f' - {message}' if message else ''))
        if message:
            print(f'{self.config.window_title}: {message}')

    def _set_busy(self, busy: bool) -> None:
        """While a job runs, the Run button(s) cancel it and the Update button(s) are disabled."""
        for button in getattr(self.builder, 'run_buttons', []):
            if busy:
                self._run_button_texts[button] = button.text()
                button.setText('■ Cancel')
            else:
                button.setText(self._run_button_texts.pop(button, button.text()))
        for button in getattr(self.builder, 'update_buttons', []):
            button.setEnabled(not busy)

    def cancel_run(self) -> None:
        if self.runner.busy:
            self.cmd_service.cancel()
            self._status('cancelling...')

    def _start_job(self, tag: str, job, message: str) -> None:
        self.cmd_service.reset()
        if self.runner.start(tag, job):
            self._set_busy(True)
            self._status(message)

    def _on_job_finished(self, tag, result, error) -> None:
        self._set_busy(False)
        if error is not None:
            self._status('failed')
            title = 'Run Error' if tag == 'main' else 'Update Analysis Error'
            self.notify_service.show_error(title, f'{error}', parent=self)
            return
        if result.get('cancelled'):
            self._status('cancelled')
            return
        self._status(None)
        if tag == 'main':
            self._finish_run(result)
        else:
            self._finish_update(result)

    # --- run / update ------------------------------------------------------------
    def run_command(self):
        if not self.presenter:
            return
        if self.runner.busy:
            # The Run button doubles as a Cancel button while a job runs
            self.cancel_run()
            return
        if not self._refresh_viewer_exports():
            return
        exe_name = self.config.exe_name
        post_script = self.config.post_script
        input_file = ''
        # Try to find primary structure/filename var used by builder
        try:
            structure_key = next(
                (k for k, t in getattr(self.builder, 'entry_types', {}).items() if t == 'isInputStructure' and k in self.builder.vars),
                None,
            )
            if structure_key and self.builder.vars[structure_key].text().strip():
                input_file = self.builder.vars[structure_key].text().strip()
            elif 'filename_0' in self.builder.vars:
                input_file = self.builder.vars['filename_0'].text().strip()
            elif 'ifile_0' in self.builder.vars:
                input_file = self.builder.vars['ifile_0'].text().strip()
        except Exception:
            input_file = ''

        try:
            plan = self.cmd_service.plan_main(
                exe_name=exe_name,
                vars_dict=self.builder.vars,
                post_script=post_script,
                input_file=input_file,
            )
        except Exception as e:
            self.notify_service.show_error('Run Error', f'Failed to prepare command: {e}', parent=self)
            return
        self._start_job('main', lambda: self.cmd_service.run_main(plan), f'running {exe_name}...')

    def _finish_run(self, result: dict) -> None:
        # Show any stderr in the log
        try:
            if result.get('result') and result['result'].stderr:
                print('Command stderr:', result['result'].stderr)
        except Exception:
            pass

        # If post_dir exists, trigger presenter callback
        post_dir = result.get('post_dir')
        if post_dir:
            self.presenter.on_post_complete(post_dir)

    def update_analysis(self):
        """Run post-analysis update with collected update_* variables and refresh outputs."""
        if not self.presenter or self.runner.busy:
            return
        post_script = self.config.post_script
        if not post_script:
            self.notify_service.show_warning('Update Analysis', 'No post-analysis script is configured.', parent=self)
            return
        try:
            plan = self.cmd_service.plan_update(post_script=post_script, vars_dict=self.builder.vars)
        except FileNotFoundError:
            self.notify_service.show_warning('Update Analysis', 'No analysis output found. Please run the main analysis first.', parent=self)
            return
        except Exception as e:
            self.notify_service.show_error('Update Analysis Error', f'Error running update analysis: {e}', parent=self)
            return
        self._start_job('update', lambda: self.cmd_service.run_update_plan(plan), 'updating analysis...')

    def _finish_update(self, result: dict) -> None:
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
        """Handle dialog close event: stop a running job, accept without confirmation."""
        self.cancel_run()
        event.accept()


def show_plugin_gui():
    """Launch the plugin GUI from PyMOL menu.
    
    This function is called by PyMOL when the user clicks the plugin menu item.
    It creates a singleton dialog that persists across menu clicks.
    """
    global _dialog
    
    if _dialog is None:
        _dialog = PluginDialog()
    else:
        _dialog._autofill_single_structure_from_viewer()
    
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
