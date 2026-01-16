"""Table rendering strategy for PyMOL."""

from __future__ import annotations
from pathlib import Path
from pymol.Qt import QtWidgets
import csv

QTableWidget = QtWidgets.QTableWidget
QTableWidgetItem = QtWidgets.QTableWidgetItem

from typing import TYPE_CHECKING
from .base import BaseStrategy
if TYPE_CHECKING:
    from ..output_service import OutputService


class TableStrategy(BaseStrategy):
    """Strategy for rendering CSV files into QTableWidget widgets."""
    
    def can_handle(self, widget, file_path: Path | None, post_dir: str) -> bool:
        return isinstance(widget, QTableWidget) and file_path is not None and file_path.exists()
    
    def render(self, service: 'OutputService', widget: QTableWidget, file_path: Path | None, post_dir: str) -> None:
        if file_path is None:
            return
        try:
            with open(file_path, 'r', encoding='utf-8') as f:
                reader = csv.reader(f)
                rows = list(reader)
                
                if rows:
                    # Use first row as headers if it looks like headers
                    has_headers = any(not cell.replace('.', '').replace('-', '').replace('+', '').isdigit() 
                                     for cell in rows[0] if cell.strip())
                    
                    if has_headers and len(rows) > 1:
                        headers = rows[0]
                        data_rows = rows[1:]
                        widget.setColumnCount(len(headers))
                        widget.setRowCount(len(data_rows))
                        widget.setHorizontalHeaderLabels(headers)
                        
                        for i, row in enumerate(data_rows):
                            for j, cell in enumerate(row):
                                widget.setItem(i, j, QTableWidgetItem(cell))
                    else:
                        # No headers, show all rows
                        widget.setColumnCount(len(rows[0]) if rows else 1)
                        widget.setRowCount(len(rows))
                        
                        for i, row in enumerate(rows):
                            for j, cell in enumerate(row):
                                widget.setItem(i, j, QTableWidgetItem(cell))
                    
                    widget.resizeColumnsToContents()
                else:
                    widget.setRowCount(1)
                    widget.setColumnCount(1)
                    widget.setItem(0, 0, QTableWidgetItem('[Empty file]'))
        except Exception as e:
            widget.setRowCount(1)
            widget.setColumnCount(1)
            widget.setItem(0, 0, QTableWidgetItem(f'[Error: {e}]'))
