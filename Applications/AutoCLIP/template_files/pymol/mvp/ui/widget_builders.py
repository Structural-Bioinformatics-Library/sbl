"""Widget builder for PyMol plugin - handles all UI creation with absolute positioning.

Uses pymol.Qt for Qt bindings to ensure PyMOL compatibility.
"""

from __future__ import annotations
from pymol.Qt import QtWidgets, QtGui, QtCore
from typing import Dict, Any, Callable
import uuid

# Import Qt classes through the pymol.Qt modules
QWidget = QtWidgets.QWidget
QScrollArea = QtWidgets.QScrollArea
QLabel = QtWidgets.QLabel
QLineEdit = QtWidgets.QLineEdit
QPushButton = QtWidgets.QPushButton
QCheckBox = QtWidgets.QCheckBox
QComboBox = QtWidgets.QComboBox
QSpinBox = QtWidgets.QSpinBox
QDoubleSpinBox = QtWidgets.QDoubleSpinBox
QVBoxLayout = QtWidgets.QVBoxLayout
QHBoxLayout = QtWidgets.QHBoxLayout
QFrame = QtWidgets.QFrame
QTextEdit = QtWidgets.QTextEdit
QTableWidget = QtWidgets.QTableWidget
QTableWidgetItem = QtWidgets.QTableWidgetItem
QSizePolicy = QtWidgets.QSizePolicy
QLayout = QtWidgets.QLayout
QFont = QtGui.QFont
Qt = QtCore.Qt


class WidgetBuilder:
    viewer_button_label = 'From PyMOL'

    def __init__(self):
        self.vars: Dict[str, Any] = {}
        self.entry_types: Dict[str, str] = {}
        self.output_widgets = []
        self.resizable_widgets = []
        # Buttons wired to on_run / on_update (disabled while a run is in progress)
        self.run_buttons = []
        self.update_buttons = []

    def _compact(self, lay: QLayout, spacing=2, margins=(0,0,0,0)):
        lay.setSpacing(spacing)
        lay.setContentsMargins(*margins)
    
    def build_input_widgets(
        self,
        parent_frame: QWidget,
        on_select_file: Callable[[str], None] = None,
        on_load_file: Callable[[str], None] = None,
        on_select_dir: Callable[[str], None] = None,
        on_run: Callable[[], None] = None,
        on_update: Callable[[], None] = None,
        on_select_viewer_model: Callable[[str], None] = None,
    ) -> Dict[str, Any]:
        """Build input panel with all form controls using absolute positioning.
        Matches VMD pattern: absolute positioning via setGeometry and inline callbacks.
        """
        # Create scrollable input container
        # TOGEN: The input widgets need to be built here
        pass 
    
    def build_output_widgets(self, parent_frame: QWidget, mono_font: QFont) -> list:
        """Build all output widgets with absolute positioning.
        
        Matches VMD pattern: creates widgets, sets geometry, stores references for resizing.
        """
        # TOGEN: The output widgets need to be built here
        
        return self.output_widgets
