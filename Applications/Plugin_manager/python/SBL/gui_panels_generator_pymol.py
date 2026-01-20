"""PyMOL panels generator helpers.

This module contains the `_PanelsGeneratorPyMOL` class which emits PyMOL-integrated
source lines using pymol.Qt for absolute-positioned output widgets (TextArea, ImageView,
TableView, HtmlView) and a scrollable input Frame container. It is imported by
`gui_codegen_pymol.py`.

The generated code uses pymol.Qt instead of PyQt6 directly, making it compatible
with PyMOL's Qt abstraction layer.
"""
from __future__ import annotations

from gui_json_schema import Widget
from gui_codegen_utils import generate_unique_id


class _PanelsGeneratorPyMOL:
    @staticmethod
    def _pymol_is_output_widget(w: Widget) -> bool:
        """Return whether a widget is an output widget for PyMOL.

        Args:
            w: Widget instance.
        Returns:
            True if the widget is one of the output types; False otherwise.
        """
        return w.type in {"TextArea", "ImageView", "TableView", "HtmlView"}
        
    @staticmethod
    def _has_absolute_positioning(w: Widget) -> bool:
        """Return True if a widget defines x, y, width, and height fields.

        Used to decide whether a widget belongs to the absolute-positioned
        output canvas and should be registered for proportional resizing.
        """
        return all(
            getattr(w, k, None) is not None for k in ("x", "y", "width", "height")
        )

    @staticmethod
    def _pymol_resolve_parent(layout_var: str) -> str:
        """Return QWidget parent expression for constructor call.

        If the provided variable name ends with "_layout" we return "None"
        because most Qt widgets accept a QWidget parent, not a layout.
        Otherwise we return the variable name as the parent.
        """
        return layout_var if not layout_var.endswith("_layout") else "None"

    @staticmethod
    def _pymol_apply_geometry(var: str, w: Widget, indent: str) -> str:
        """Return a setGeometry(...) line for absolute positioning.

        The geometry uses integer pixel values from the widget spec.
        """
        return f"{indent}{var}.setGeometry({w.x}, {w.y}, {w.width}, {w.height})"

    @staticmethod
    def _pymol_safe_add(layout_var: str, var: str, indent: str) -> str:
        """Return lines to attach a child to a parent or layout safely.

        Adds the widget to a layout when layout_var ends with "_layout";
        otherwise ensures the parent has a layout and adds the child there.
        """
        if layout_var.endswith("_layout"):
            return f"{indent}{layout_var}.addWidget({var})"
        return (
            f"{indent}if {layout_var}.layout() is None:\n"
            f"{indent}    {layout_var}.setLayout(QVBoxLayout())\n"
            f"{indent}{layout_var}.layout().addWidget({var})"
        )

    @staticmethod
    def _pymol_text_area(widget: Widget, layout_var: str, indent: str) -> list[str]:
        """Compose lines for a read-only text area and register for refresh.

        Applies a monospace font and, when file_path is provided, adds the
        widget to output_widgets so the generated program can reload content
        after running analysis/post-analysis.
        """
        var = f"text_area_{generate_unique_id()}"
        parent = _PanelsGeneratorPyMOL._pymol_resolve_parent(layout_var)
        lines = [
            f"{indent}{var} = QTextEdit({parent})",
            f"{indent}{var}.setReadOnly(True)",
            f"{indent}{var}.setPlainText('Results will appear here after running the analysis.')",
            f"{indent}# Apply monospace font for consistent display across systems",
            f"{indent}{var}.setFont(mono_font)",
        ]
        if getattr(widget, "file_path", None):
            lines += [
                f"{indent}{var}.file_path = r'{widget.file_path}'",
                f"{indent}if not hasattr(self, 'output_widgets'): self.output_widgets = []",
                f"{indent}self.output_widgets.append({var})",
            ]
        
        geometry_line = (
            _PanelsGeneratorPyMOL._pymol_apply_geometry(var, widget, indent)
            if _PanelsGeneratorPyMOL._has_absolute_positioning(widget)
            else _PanelsGeneratorPyMOL._pymol_safe_add(layout_var, var, indent)
        )
        lines.append(geometry_line)
        
        if _PanelsGeneratorPyMOL._has_absolute_positioning(widget):
            lines.append(f"{indent}")
            lines.append(f"{indent}# Add to resizable widgets")
            lines.append(f"{indent}self.resizable_widgets.append({{'widget': {var}, 'orig_x': {widget.x}, 'orig_y': {widget.y}, 'orig_width': {widget.width}, 'orig_height': {widget.height}}})")
        
        return lines

    @staticmethod
    def _pymol_image_view(widget: Widget, layout_var: str, indent: str) -> list[str]:
        """Compose lines for an image container and register for refresh.

        Displays PNGs directly; renders PDFs via PyMuPDF when available. For
        .dat sidecar files, the generated app renders a histogram using
        Matplotlib embedded in Qt.
        """
        var = f"image_view_{generate_unique_id()}"
        parent = _PanelsGeneratorPyMOL._pymol_resolve_parent(layout_var)
        lines = [
            f"{indent}{var} = QLabel({parent})",
            f"{indent}{var}.setAlignment(Qt.AlignmentFlag.AlignCenter)",
            f"{indent}{var}.setStyleSheet('border: 1px solid gray;')",
            f"{indent}{var}.setText('Image will appear here')",
        ]
        if getattr(widget, "file_path", None):
            lines += [
                f"{indent}{var}.file_path = r'{widget.file_path}'",
                f"{indent}{var}.max_width = {getattr(widget, 'width', 600) or 600}",
                f"{indent}{var}.max_height = {getattr(widget, 'height', 400) or 400}",
                f"{indent}if not hasattr(self, 'output_widgets'): self.output_widgets = []",
                f"{indent}self.output_widgets.append({var})",
            ]
        
        geometry_line = (
            _PanelsGeneratorPyMOL._pymol_apply_geometry(var, widget, indent)
            if _PanelsGeneratorPyMOL._has_absolute_positioning(widget)
            else _PanelsGeneratorPyMOL._pymol_safe_add(layout_var, var, indent)
        )
        lines.append(geometry_line)

        if _PanelsGeneratorPyMOL._has_absolute_positioning(widget):
            lines.append(f"{indent}")
            lines.append(f"{indent}# Add to resizable widgets")
            lines.append(f"{indent}self.resizable_widgets.append({{'widget': {var}, 'orig_x': {widget.x}, 'orig_y': {widget.y}, 'orig_width': {widget.width}, 'orig_height': {widget.height}}})")
        
        return lines

    @staticmethod
    def _pymol_table_view(widget: Widget, layout_var: str, indent: str) -> list[str]:
        """Compose lines for a QTableWidget and register for refresh.

        The generated app expects a CSV where the last column stores tooltip
        text displayed on the first column's cells with an info marker.
        """
        var = f"table_view_{generate_unique_id()}"
        parent = _PanelsGeneratorPyMOL._pymol_resolve_parent(layout_var)
        lines = [
            f"{indent}{var} = QTableWidget({parent})",
            f"{indent}{var}.setRowCount(1)",
            f"{indent}{var}.setColumnCount(1)",
            f"{indent}{var}.setItem(0, 0, QTableWidgetItem('Data will appear here'))",
        ]
        if getattr(widget, "file_path", None):
            lines += [
                f"{indent}{var}.file_path = r'{widget.file_path}'",
                f"{indent}if not hasattr(self, 'output_widgets'): self.output_widgets = []",
                f"{indent}self.output_widgets.append({var})",
            ]
        
        geometry_line = (
            _PanelsGeneratorPyMOL._pymol_apply_geometry(var, widget, indent)
            if _PanelsGeneratorPyMOL._has_absolute_positioning(widget)
            else _PanelsGeneratorPyMOL._pymol_safe_add(layout_var, var, indent)
        )
        lines.append(geometry_line)

        if _PanelsGeneratorPyMOL._has_absolute_positioning(widget):
            lines.append(f"{indent}")
            lines.append(f"{indent}# Add to resizable widgets")
            lines.append(f"{indent}self.resizable_widgets.append({{'widget': {var}, 'orig_x': {widget.x}, 'orig_y': {widget.y}, 'orig_width': {widget.width}, 'orig_height': {widget.height}}})")
        
        return lines
    
    @staticmethod
    def _pymol_html_view(widget: Widget, layout_var: str, indent: str) -> list[str]:
        """Compose lines for an HTML container (single file or tabbed notebook).

        Uses QWebEngineView when available, otherwise QTextBrowser, and
        registers the container for output refresh.
        """
        var = f"html_view_{generate_unique_id()}"
        parent = _PanelsGeneratorPyMOL._pymol_resolve_parent(layout_var)
        lines = [
            f"{indent}{var} = QWidget({parent})",
            f"{indent}{var}.setStyleSheet('border: 1px solid gray; background: white;')",
            f"{indent}{var}.is_html_view = True",
        ]
        if getattr(widget, "file_path", None):
            lines += [f"{indent}{var}.file_path = r'{widget.file_path}'"]
        if getattr(widget, "files_glob", None):
            lines += [f"{indent}{var}.files_glob = r'{widget.files_glob}'"]
        lines += [
            f"{indent}if not hasattr(self, 'output_widgets'): self.output_widgets = []",
            f"{indent}self.output_widgets.append({var})",
        ]
        geometry_line = (
            _PanelsGeneratorPyMOL._pymol_apply_geometry(var, widget, indent)
            if _PanelsGeneratorPyMOL._has_absolute_positioning(widget)
            else _PanelsGeneratorPyMOL._pymol_safe_add(layout_var, var, indent)
        )
        lines.append(geometry_line)
        if _PanelsGeneratorPyMOL._has_absolute_positioning(widget):
            lines += [
                f"{indent}",
                f"{indent}# Add to resizable widgets",
                f"{indent}self.resizable_widgets.append({{'widget': {var}, 'orig_x': {widget.x}, 'orig_y': {widget.y}, 'orig_width': {widget.width}, 'orig_height': {widget.height}}})",
            ]
        return lines
