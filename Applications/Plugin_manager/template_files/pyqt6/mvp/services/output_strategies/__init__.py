"""Output strategies for rendering different file types."""

from .text import TextStrategy
from .table import TableStrategy
from .image import ImageStrategy
from .pdf import PdfStrategy
from .html import HtmlStrategy

__all__ = [
    'TextStrategy',
    'TableStrategy',
    'ImageStrategy',
    'PdfStrategy',
    'HtmlStrategy',
]
