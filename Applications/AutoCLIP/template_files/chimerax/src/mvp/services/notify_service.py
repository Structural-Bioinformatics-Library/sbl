"""Notification service for ChimeraX plugin.

Uses the Qt bindings shipped with ChimeraX.
"""

from Qt import QtWidgets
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
    
    def ask_yes_no(self, title: str, message: str, parent: Optional[QWidget] = None) -> bool:
        """Ask a yes/no question; True for Yes."""
        buttons = QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No
        answer = QMessageBox.question(parent, title, message, buttons, QMessageBox.StandardButton.Yes)
        return answer == QMessageBox.StandardButton.Yes

    def show_info(self, title: str, message: str, parent: Optional[QWidget] = None) -> None:
        """Show information message box."""
        QMessageBox.information(parent, title, message)
