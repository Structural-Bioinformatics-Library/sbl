"""Helper to emit PyMOL widget code lines from GUI schema widgets.

This module uses pymol.Qt bindings instead of PyQt6 directly, making it
compatible with PyMOL's Qt abstraction layer for integrated plugins.
"""
from __future__ import annotations

from gui_json_schema import Widget
from gui_panels_generator_pymol import _PanelsGeneratorPyMOL
from gui_codegen_utils import generate_unique_id, sanitize_name


class _WidgetGeneratorPyMOL:
    @staticmethod
    def generate_pymol_widget(
        widget: Widget,
        layout_var: str = "main_frame",
        indent: str = "",
        created_vars: set | None = None,
    ) -> list[str]:
        """Generate PyMOL code lines for a widget and its children.

        Dispatches by widget type and composes strings that become the eventual
        source code. Uses pymol.Qt bindings.

        Args:
            widget: The widget spec to render.
            layout_var: The parent container or layout variable name.
            indent: Indentation to apply to each emitted line.
            created_vars: Track variable names.

        Returns:
            A list of PyMOL code lines for this widget.
        """
        wtype = getattr(widget, "type", "")
        if wtype == "TextArea":
            return _PanelsGeneratorPyMOL._pymol_text_area(widget, layout_var, indent)
        if wtype == "ImageView":
            return _PanelsGeneratorPyMOL._pymol_image_view(widget, layout_var, indent)
        if wtype == "TableView":
            return _PanelsGeneratorPyMOL._pymol_table_view(widget, layout_var, indent)
        if wtype == "HtmlView":
            return _PanelsGeneratorPyMOL._pymol_html_view(widget, layout_var, indent)
        if wtype == "Label":
            return _WidgetGeneratorPyMOL._pymol_label(widget, layout_var, indent)
        if wtype == "Entry":
            return _WidgetGeneratorPyMOL._pymol_entry(widget, layout_var, indent)
        if wtype == "Checkbox":
            return _WidgetGeneratorPyMOL._pymol_checkbox(widget, layout_var, indent)
        if wtype == "Button":
            return _WidgetGeneratorPyMOL._pymol_button(widget, layout_var, indent)
        if wtype == "Frame":
            return _WidgetGeneratorPyMOL._pymol_frame(
                widget, layout_var, indent, created_vars
            )
        return []  # Unknown widget type; emit nothing
    
    @staticmethod
    def _pymol_label(widget: Widget, layout_var: str, indent: str) -> list[str]:
        """Compose lines for a label with optional bold style and tooltip.

        Also supports info-only glyph labels (ⓘ/ℹ️/?) used as tooltips.
        """
        var = f"label_{generate_unique_id()}"
        text = getattr(widget, "label", "") or ""
        hint = getattr(widget, "hint", None)
        parent = _PanelsGeneratorPyMOL._pymol_resolve_parent(layout_var)
        lines = [f"{indent}{var} = QLabel('{text}', {parent})"]
        if getattr(widget, "style", None) == "bold":
            lines.append(f"{indent}{var}.setStyleSheet('font-weight: bold;')")
        if hint and text.strip() in {"ⓘ", "ℹ️", "?"}:
            lines.append(f"{indent}{var}.setToolTip('{hint}')")
        lines.append(
            _PanelsGeneratorPyMOL._pymol_apply_geometry(var, widget, indent)
            if _PanelsGeneratorPyMOL._has_absolute_positioning(widget)
            else _PanelsGeneratorPyMOL._pymol_safe_add(layout_var, var, indent)
        )
        return lines
    
    @staticmethod
    def _pymol_entry(widget: Widget, layout_var: str, indent: str) -> list[str]:
        """Compose lines for a single-line text entry and associated label.

        Certain directory-like flags receive a default temporary path using a
        UUID so each run writes to its own folder.
        """
        var = f"entry_{generate_unique_id()}"
        parent = _PanelsGeneratorPyMOL._pymol_resolve_parent(layout_var)
        varname = getattr(
            widget, "widgetvariable", None
        ) or sanitize_name(getattr(widget, "label", f"var_{var}"))
        default = getattr(widget, "defaultvalue", None)
        label_text = getattr(widget, "label", None) or var
        if label_text == "--directory-output" or label_text == "--output-dir" or "--prefix-dir" in label_text or "--odir" in label_text or "--odpath" in label_text:
            default = "f'/tmp/run_{uuid.uuid4()}'"
        lines = []
        if label_text:
            lab = f"label_{generate_unique_id()}"
            lines += [
                f"{indent}{lab} = QLabel('{label_text}', {parent})",
                f"{indent}{lab}.setStyleSheet('font-family: Helvetica; font-weight: bold;')",
            ]
            lines.append(_PanelsGeneratorPyMOL._pymol_safe_add(layout_var, lab, indent))
        lines += [
            f"{indent}{var} = QLineEdit({parent})",
            f"{indent}{var}.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Fixed)",
            f"{indent}self.vars['{varname}'] = {var}",
        ]
        if getattr(widget, "label", None):
            lines.append(f"{indent}{var}.setPlaceholderText('{widget.label}')")
        if default is None or default == '[]':
            pass  # No default to set
        elif default:
            # Handle different default value types for setText()
            if isinstance(default, str) and (default.startswith("f'") or default.startswith('f"')):
                # f-string, use as-is
                lines.append(f"{indent}{var}.setText({default})")
            elif isinstance(default, str) and not (default.startswith("'") or default.startswith('"')):
                # String that's not already quoted, add quotes
                lines.append(f"{indent}{var}.setText('{default}')")
            else:
                # Everything else (numbers, quoted strings, variables), convert to string
                lines.append(f"{indent}{var}.setText(str({default}))")
        lines.append(
            _PanelsGeneratorPyMOL._pymol_apply_geometry(var, widget, indent)
            if _PanelsGeneratorPyMOL._has_absolute_positioning(widget)
            else _PanelsGeneratorPyMOL._pymol_safe_add(layout_var, var, indent)
        )
        return lines
    
    @staticmethod
    def _pymol_checkbox(widget: Widget, layout_var: str, indent: str) -> list[str]:
        """Compose lines for a checkbox and store it by normalized flag name."""
        var = f"checkbox_{generate_unique_id()}"
        parent = _PanelsGeneratorPyMOL._pymol_resolve_parent(layout_var)
        flag = (getattr(widget, "flag", "") or "").lstrip("-").replace(
            "-", "_"
        ) or "flag"
        label = getattr(widget, "label", "") or ""
        default = getattr(widget, "defaultvalue", None)
        lines = [
            f"{indent}{var} = QCheckBox('{label}', {parent})",
            f'{indent}{var}.setStyleSheet("""',
            f"{indent}    QCheckBox {{ margin:0px; padding:0px; }}",
            f"{indent}    QCheckBox::indicator {{ width:14px; height:14px; }}",
            f'{indent}""")',
            f"{indent}self.vars['{flag}'] = {var}",
        ]
        # Apply default checked state if provided.
        if default is not None and default != "[]":
            if isinstance(default, str):
                low = default.lower()
                value = low in {"1", "true", "yes", "on", "y", "t"}
            else:
                value = bool(default)
            lines.append(f"{indent}{var}.setChecked({str(value)})")

        lines.append(
            (
                _PanelsGeneratorPyMOL._pymol_apply_geometry(var, widget, indent)
                if _PanelsGeneratorPyMOL._has_absolute_positioning(widget)
                else _PanelsGeneratorPyMOL._pymol_safe_add(layout_var, var, indent)
            )
        )
        return lines

    @staticmethod
    def _pymol_button(widget: Widget, layout_var: str, indent: str) -> list[str]:
        """Compose lines for a button and connect its action.

        Supports actions: file_dialog, dir_dialog, run_command, update_analysis
        with distinct visual styling for Run and Update variants.
        """
        var = f"button_{generate_unique_id()}"
        parent = _PanelsGeneratorPyMOL._pymol_resolve_parent(layout_var)
        text = getattr(widget, "label", None) or "Button"
        action = getattr(widget, "action", None)
        variable = getattr(
            widget, "widgetvariable", None
        ) or sanitize_name(getattr(widget, "label", "var"))
        hint = getattr(widget, "hint", None)

        if action == "run_command":
            text = "▶ " + text
            lines = [
                f"{indent}{var} = QPushButton('{text}')",
                f"{indent}{var}.setFont(QFont('Helvetica', 12, QFont.Weight.Bold))",
                f"{indent}{var}.setCursor(Qt.CursorShape.PointingHandCursor)",
                f'{indent}{var}.setStyleSheet("""',
                f"{indent}    QPushButton {{",
                f"{indent}        background-color: #4CAF50;",
                f"{indent}        color: white;",
                f"{indent}        border-radius: 10px;",
                f"{indent}        padding: 10px 20px;",
                f"{indent}        font-size: 14px;",
                f"{indent}    }}",
                f"{indent}    QPushButton:hover {{ background-color: #45a049; }}",
                f"{indent}    QPushButton:pressed {{ background-color: #388e3c; }}",
                f'{indent}""")',
            ]
        elif action == "update_analysis":
            text = "⟳ " + text
            lines = [
                f"{indent}{var} = QPushButton('{text}')",
                f"{indent}{var}.setFont(QFont('Helvetica', 11, QFont.Weight.DemiBold))",
                f"{indent}{var}.setCursor(Qt.CursorShape.PointingHandCursor)",
                f'{indent}{var}.setStyleSheet("""',
                f"{indent}    QPushButton {{",
                f"{indent}        background-color: #1976D2;",  # Blue
                f"{indent}        color: white;",
                f"{indent}        border-radius: 10px;",
                f"{indent}        padding: 8px 18px;",
                f"{indent}        font-size: 13px;",
                f"{indent}    }}",
                f"{indent}    QPushButton:hover {{ background-color: #1565C0; }}",
                f"{indent}    QPushButton:pressed {{ background-color: #0D47A1; }}",
                f'{indent}""")',
            ]
        else:
            lines = [f"{indent}{var} = QPushButton('{text}', {parent})"]

        if action == "file_dialog":
            lines.append(f"{indent}{var}.clicked.connect(lambda: on_select_file('{variable}'))")
        elif action == "dir_dialog":
            lines.append(f"{indent}{var}.clicked.connect(lambda: on_select_dir('{variable}'))")
        elif action == "run_command":
            lines.append(f"{indent}{var}.clicked.connect(on_run)")
        elif action == "update_analysis":
            lines.append(f"{indent}{var}.clicked.connect(on_update)")
        elif action == "load_file_to_viewer":
            lines.append(f"{indent}{var}.clicked.connect(lambda: on_load_file('{variable}'))")
        else:
            lines.append(f"{indent}{var}.clicked.connect(self.dummy_action)")

        if hint:
            lines.append(f"{indent}{var}.setToolTip('{hint}')")

        lines.append(
            _PanelsGeneratorPyMOL._pymol_apply_geometry(var, widget, indent)
            if _PanelsGeneratorPyMOL._has_absolute_positioning(widget)
            else _PanelsGeneratorPyMOL._pymol_safe_add(layout_var, var, indent)
        )
        return lines

    @staticmethod
    def _pymol_frame(
        widget: Widget, layout_var: str, indent: str, created_vars: set | None
    ) -> list[str]:
        """Compose lines for a frame (flow layout). Absolute frames are scrollable.

        When absolutely positioned, the frame is hosted in a QScrollArea and
        registered for proportional resizing. Children are emitted recursively
        into a horizontal or vertical layout according to the spec.
        """
        # Absolute-positioned frame -> wrap children in a QScrollArea for usability.
        if _PanelsGeneratorPyMOL._has_absolute_positioning(widget):
            frame = f"frame_{generate_unique_id()}"
            scroll = f"scroll_{generate_unique_id()}"
            inner = f"{frame}_layout"
            lines = [
                f"{indent}{scroll} = QScrollArea({_PanelsGeneratorPyMOL._pymol_resolve_parent(layout_var)})",
                f"{indent}{scroll}.setGeometry({widget.x}, {widget.y}, {widget.width}, {widget.height})",
                f"{indent}{scroll}.setWidgetResizable(True)",
                f"{indent}{scroll}.setFrameShape(QFrame.Shape.StyledPanel)",
                f"{indent}",
                f"{indent}# Add to resizable widgets",
                f"{indent}self.resizable_widgets.append({{'widget': {scroll}, 'orig_x': {widget.x}, 'orig_y': {widget.y}, 'orig_width': {widget.width}, 'orig_height': {widget.height}}})",
                f"{indent}",
                f"{indent}{frame} = QWidget()",
                f"{indent}{scroll}.setWidget({frame})",
                (
                    f"{indent}{inner} = QHBoxLayout()"
                    if getattr(widget, "layout", "") == "horizontal"
                    else f"{indent}{inner} = QVBoxLayout()"
                ),
                f"{indent}self._compact({inner}, spacing=2, margins=(2,2,2,2))",
                f"{indent}{frame}.setLayout({inner})",
            ]
            for child in getattr(widget, "children", []) or []:
                lines.extend(
                    _WidgetGeneratorPyMOL.generate_pymol_widget(
                        child,
                        layout_var=inner,
                        indent=indent,
                        created_vars=created_vars,
                    )
                )
            return lines

        # Flow layout frame.
        frame = f"frame_{generate_unique_id()}"
        inner = f"{frame}_layout"
        lines = [
            f"{indent}{frame} = QWidget({_PanelsGeneratorPyMOL._pymol_resolve_parent(layout_var)})",
            (
                f"{indent}{inner} = QHBoxLayout()"
                if getattr(widget, "layout", "") == "horizontal"
                else f"{indent}{inner} = QVBoxLayout()"
            ),
            f"{indent}self._compact({inner})",
            f"{indent}{frame}.setLayout({inner})",
        ]
        for child in getattr(widget, "children", []) or []:
            lines.extend(
                _WidgetGeneratorPyMOL.generate_pymol_widget(
                    child, layout_var=inner, indent=indent, created_vars=created_vars
                )
            )
        lines.append(
            _PanelsGeneratorPyMOL._pymol_apply_geometry(frame, widget, indent)
            if _PanelsGeneratorPyMOL._has_absolute_positioning(widget)
            else _PanelsGeneratorPyMOL._pymol_safe_add(layout_var, frame, indent)
        )
        return lines
