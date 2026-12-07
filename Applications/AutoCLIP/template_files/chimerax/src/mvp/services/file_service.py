"""File service for ChimeraX plugin.

Uses the Qt bindings shipped with ChimeraX.
"""

from Qt import QtWidgets
from typing import Optional

QFileDialog = QtWidgets.QFileDialog
QWidget = QtWidgets.QWidget


class FileService:
    def select_file(self, parent: Optional[QWidget] = None) -> Optional[str]:
        """Open file dialog and return selected path."""
        fname, _ = QFileDialog.getOpenFileName(
            parent,
            'Select structure or input file',
            '',
            'Structure Files (*.pdb *.cif *.mmcif *.ent);;PDB Files (*.pdb);;mmCIF Files (*.cif *.mmcif);;All Files (*)',
        )
        return fname if fname else None
    
    def select_directory(self, parent: Optional[QWidget] = None) -> Optional[str]:
        """Open directory dialog and return selected path."""
        dirname = QFileDialog.getExistingDirectory(parent, 'Select Directory')
        return dirname if dirname else None
