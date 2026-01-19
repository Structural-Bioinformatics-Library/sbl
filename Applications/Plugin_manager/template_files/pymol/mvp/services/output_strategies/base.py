"""Base strategy for output rendering in PyMOL."""

from __future__ import annotations
from abc import ABC, abstractmethod
from typing import TYPE_CHECKING
from pymol.Qt import QtWidgets

QWidget = QtWidgets.QWidget

if TYPE_CHECKING:
    from pathlib import Path
    from ..output_service import OutputService


class BaseStrategy(ABC):
    """Base strategy for output rendering."""
    
    @abstractmethod
    def can_handle(self, widget: QWidget, file_path: Path | None, post_dir: str) -> bool:
        """Check if this strategy can handle the given widget and file."""
        pass
    
    @abstractmethod
    def render(self, service: 'OutputService', widget: QWidget, file_path: Path | None, post_dir: str) -> None:
        """Render content into the widget."""
        pass
