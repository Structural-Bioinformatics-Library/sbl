"""Widget builder for PyMol plugin - handles all UI creation with absolute positioning."""

from __future__ import annotations
from PyQt6.QtWidgets import (
    QWidget, QScrollArea, QLabel, QLineEdit, QPushButton, QCheckBox, QComboBox,
    QSpinBox, QDoubleSpinBox,
    QVBoxLayout, QHBoxLayout, QFrame, QTextEdit, QTableWidget, QTableWidgetItem,
    QSizePolicy, QLayout
)
from PyQt6.QtGui import QFont
from PyQt6.QtCore import Qt
from typing import Dict, Any, Callable
import uuid


class WidgetBuilder:
    # The generated code adds a button with this label next to isInputStructure entries only when
    # build_input_widgets receives on_select_viewer_model: the standalone GUI has no viewer.
    viewer_button_label = 'From viewer'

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
