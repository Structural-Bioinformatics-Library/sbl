"""Notification service for PyMol plugin.

Uses pymol.Qt for Qt bindings.
"""

from pymol.Qt import QtWidgets
from typing import Optional

QMessageBox = QtWidgets.QMessageBox
QWidget = QtWidgets.QWidget


class NotifyService:
    def print_message(self, msg: str) -> None:
        """Print message to console."""
        print(msg)
    
    def show_error(self, title: str, message: str, parent: Optional[QWidget] = None) -> None:
        """Show error message box."""
        QMessageBox.critical(parent, title, message)
    
    def show_warning(self, title: str, message: str, parent: Optional[QWidget] = None) -> None:
        """Show warning message box."""
        QMessageBox.warning(parent, title, message)
    
    def show_info(self, title: str, message: str, parent: Optional[QWidget] = None) -> None:
        """Show information message box."""
        QMessageBox.information(parent, title, message)
