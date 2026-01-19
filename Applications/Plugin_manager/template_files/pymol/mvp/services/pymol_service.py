"""PyMOL integration service."""

from __future__ import annotations
import os
from pathlib import Path
from pymol.Qt import QtWidgets

QMessageBox = QtWidgets.QMessageBox
QDialog = QtWidgets.QDialog
QVBoxLayout = QtWidgets.QVBoxLayout
QTextEdit = QtWidgets.QTextEdit

try:
    import pymol.cmd
    PYMOL_AVAILABLE = True
except ImportError:
    PYMOL_AVAILABLE = False


class PyMolService:
    def __init__(self):
        self.available = PYMOL_AVAILABLE

    def load_file_to_viewer(self, file_path: str) -> None:
        """Load a PDB/CIF file into PyMOL or display other files in a text viewer."""
        if not file_path or not os.path.exists(file_path):
            QMessageBox.warning(None, 'File Not Found', f'The file was not found:\n{file_path}')
            return

        ext = os.path.splitext(file_path)[1].lower()
        if ext in ['.pdb', '.cif']:
            if PYMOL_AVAILABLE:
                try:
                    pymol.cmd.load(file_path)
                    pymol.cmd.refresh()
                    print(f'Loaded structure {file_path} into PyMOL.')
                except Exception as e:
                    QMessageBox.warning(None, 'PyMOL Load Error', f'Failed to load structure:\n{e}')
            else:
                QMessageBox.information(None, 'PyMOL Not Available', 'PyMOL is not available for visualization.')
        else:
            # Display content in a new window for other file types
            self._display_file_content(file_path)

    def _display_file_content(self, file_path: str) -> None:
        """Display file content in a new window."""
        try:
            content = Path(file_path).read_text(encoding='utf-8', errors='ignore')
            viewer = QDialog()
            viewer.setWindowTitle(os.path.basename(file_path))
            viewer.resize(800, 600)
            layout = QVBoxLayout(viewer)
            text_edit = QTextEdit()
            text_edit.setPlainText(content)
            text_edit.setReadOnly(True)
            layout.addWidget(text_edit)
            viewer.exec()
        except Exception as e:
            QMessageBox.warning(None, 'File Read Error', f'Failed to read or display file:\n{e}')

    def visualize(self, post_dir: str | Path) -> None:
        """Load visualization files in PyMOL if available."""
        if not PYMOL_AVAILABLE:
            print('PyMOL not available for visualization')
            return
        
        post_path = Path(post_dir) if isinstance(post_dir, str) else post_dir
        
        if not post_path.exists():
            print(f'Missing post output directory; cannot visualize in PyMOL: {post_path}')
            return
        
        try:
            print('Loading visualization files in PyMOL...')
            
            # Clear existing molecules
            try:
                pymol.cmd.delete('all')
                print('Cleared existing PyMOL objects')
            except Exception as e:
                print(f'Warning: Failed to clear PyMOL objects: {e}')
            
            # Load all .py files (PyMOL scripts) in sorted order
            py_files = sorted([f for f in post_path.iterdir() if f.suffix == '.py'])
            for py_file in py_files:
                try:
                    pymol.cmd.do(f'run {py_file}')
                    print(f'Executed PyMOL script: {py_file.name}')
                except Exception as e:
                    print(f'[PyMOL script error] {py_file.name}: {e}')
                    QMessageBox.warning(None, 'PyMOL Script Warning', f'Failed to execute {py_file.name}:\n{str(e)}')
            
            pymol.cmd.refresh()
            print('PyMOL visualization completed')
            
        except Exception as e:
            print(f'Error in PyMOL visualization: {e}')
            QMessageBox.warning(None, 'PyMOL Visualization Warning', f'PyMOL visualization failed:\n{str(e)}')
