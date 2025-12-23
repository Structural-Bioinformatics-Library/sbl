"""Helper to emit Tkinter widget code lines from GUI schema widgets.
"""
from __future__ import annotations

from typing import List

from gui_codegen import CodeGenerator
from gui_json_schema import Widget
from gui_panels_generator_tkinter import _PanelsGeneratorTkinter
from gui_codegen_utils import sanitize_name


class _WidgetGeneratorTkinter:
    @staticmethod
    def generate_tkinter_widget(
        widget: Widget,
        parent: str = "main_frame",
        indent: str = "",
        row_var: str = "row",
        col: int = 0,
        created_vars: set | None = None,
    ) -> List[str]:
        """Emit Tkinter source lines for a single widget from the JSON schema.

        Supported types include: ``Label``, ``Entry``, ``Checkbox``, ``Button``,
        and composite ``Frame`` for input panels; and absolute-positioned
        ``TextArea``, ``ImageView``, ``TableView``, and ``HtmlView`` for output
        panels.

        Behavior:
        - If the widget defines absolute geometry, dispatch to the corresponding
        absolute emitter; otherwise, use a simple grid layout within the input
        panel.
        - ``created_vars`` is used to avoid re-declaring Tkinter variables.
        """
        created_vars = created_vars or set()
        if _PanelsGeneratorTkinter._tk_has_absolute_positioning(widget):
            wtype = getattr(widget, "type", "")
            if wtype == "TextArea":
                return _PanelsGeneratorTkinter._tk_abs_text_area(widget, parent, indent)
            if wtype == "ImageView":
                return _PanelsGeneratorTkinter._tk_abs_image_view(widget, parent, indent)
            if wtype == "TableView":
                return _PanelsGeneratorTkinter._tk_abs_table_view(widget, parent, indent)
            if wtype == "HtmlView":
                return _PanelsGeneratorTkinter._tk_abs_html_view(widget, parent, indent)
            if wtype == "Frame":
                return _PanelsGeneratorTkinter._tk_abs_frame(widget, parent, indent)
            return []

        # Widget without absolute position is in the input panel
        lines: list[str] = []
        wtype = getattr(widget, "type", "")

        if wtype == "Label":
            label_text = getattr(widget, "label", "") or ""
            hint = getattr(widget, "hint", None)
            if hint and label_text.strip() in {"ⓘ", "ℹ️", "?"}:
                lines += [
                    f"{indent}info_lbl = ttk.Label({parent}, text='{label_text}')",
                    f"{indent}info_lbl.grid(row={row_var}, column={col}, sticky='w', padx=2)",
                    f"{indent}Hovertip(info_lbl, '{hint.replace('\\n', ' ')}', hover_delay=500)",
                ]
            else:
                lines.append(
                    f"{indent}ttk.Label({parent}, text='{label_text}', font=('Helvetica', 12, 'bold')).grid(row={row_var}, column={col}, sticky='w')"
                )
            return lines

        if wtype == "Entry":
            var = getattr(
                widget, "widgetvariable", None
            ) or CodeGenerator.sanitize_name(getattr(widget, "label", "entry"))
            label_text = getattr(widget, "label", None) or var
            default = getattr(widget, "defaultvalue", None)
            entry_type = getattr(widget, "entry_type", None)
            if (
                label_text == "--directory-output"
                or label_text == "--output-dir"
                or "--prefix-dir" in label_text
                or "--odir" in label_text
                or "--odpath" in label_text
            ):
                default = "f'/tmp/run_{uuid.uuid4()}'"
            if var not in created_vars:
                lines.append(f"{indent}self.vars['{var}'] = tk.StringVar()")
                created_vars.add(var)
            if entry_type:
                lines.append(f"{indent}self.entry_types['{var}'] = '{entry_type}'")
            lines += [
                f"{indent}ttk.Label({parent}, text='{label_text}', font=('Helvetica', 12, 'bold')).grid(row={row_var}, column={col}, sticky='w')",
                f"{indent}entry = ttk.Entry({parent}, textvariable=self.vars['{var}'])",
            ]
            
            if default is None or default == '[]':
                pass  # No default to set
            elif isinstance(default, str):
                if default.startswith("f'") or default.startswith('f"'):
                    lines.append(f"{indent}self.vars['{var}'].set({default})")
                else:
                    lines.append(f"{indent}self.vars['{var}'].set('{default}')")
            else:
                lines.append(f"{indent}self.vars['{var}'].set({default})")

            # VMD-specific convenience: if this entry represents an input
            # structure, and VMD already has a top molecule loaded, auto-fill
            # with the molecule filename (but only when the entry is empty).
            if entry_type == "isInputStructure":
                lines += [
                    f"{indent}if vmd_service is not None:",
                    f"{indent}    _top_fn = vmd_service.get_top_molecule_filename()",
                    f"{indent}    if _top_fn and not self.vars['{var}'].get().strip():",
                    f"{indent}        self.vars['{var}'].set(_top_fn)",
                ]
                
            lines += [
                f"{indent}entry.grid(row={row_var}, column={col+1}, sticky='ew', pady=2)",
            ]
            return lines

        if wtype == "Checkbox":
            var = (getattr(widget, "flag", "") or "").lstrip("-").replace("-", "_") or "flag"
            label = getattr(widget, "label", "") or ""
            default = getattr(widget, "defaultvalue", None)
            if var not in created_vars:
                lines.append(f"{indent}self.vars['{var}'] = tk.BooleanVar()")
                created_vars.add(var)
                # Apply default checked state if provided.
                if default is not None and default != "[]":
                    if isinstance(default, str):
                        low = default.lower()
                        value = low in {"1", "true", "yes", "on", "y", "t"}
                    else:
                        value = bool(default)
                    lines.append(f"{indent}self.vars['{var}'].set({str(value)})")
            lines += [
                f"{indent}cb = ttk.Checkbutton({parent}, text='{label}', variable=self.vars['{var}'])",
                f"{indent}cb.grid(row={row_var}, column={col}, sticky='w', pady=2)",
            ]
            return lines

        if wtype == "Button":
            text = getattr(widget, "label", None) or "Button"
            action = getattr(widget, "action", None)
            var = getattr(
                widget, "widgetvariable", None
            ) or sanitize_name(getattr(widget, "label", "var"))
            hint = getattr(widget, "hint", None)
            if action == "file_dialog":
                cmd = f"(lambda v='{var}': on_select_file(v))"
            elif action == "dir_dialog":
                cmd = f"(lambda v='{var}': on_select_dir(v))"
            elif action == "run_command":
                cmd = "on_run"
            elif action == "update_analysis":
                cmd = "on_update"
            elif action == "load_file_to_viewer":
                cmd = f"(lambda v='{var}': on_load_file(v))"
            else:
                cmd = "self.dummy_action"
            if action not in ["run_command", "update_analysis"]:
                lines += [
                    f"{indent}btn = ttk.Button({parent}, text='{text}', command={cmd})",
                    f"{indent}btn.grid(row={row_var}, column={col}, sticky='w', pady=2)",
                ]
            else:
                if action == "update_analysis":
                    text = "⟳ " + text
                else:
                    text = "▶ " + text
                font = '("Helvetica", 12, "bold")'
                lines += [
                    f"{indent}btn = tk.Button({parent}, text='{text}', font={font}, padx=10, pady=5, command={cmd})",
                    f"{indent}btn.grid(row={row_var}, column={col+1}, sticky='w', pady=2)",
                ]
            if hint:
                lines.append(f"{indent}Hovertip(btn, '{hint}', hover_delay=500)")
            return lines

        if wtype == "Frame" and getattr(widget, "children", None):
            cur_col = 0
            for child in widget.children:
                child_lines = _WidgetGeneratorTkinter.generate_tkinter_widget(
                    child,
                    parent=parent,
                    indent=indent,
                    row_var=row_var,
                    col=cur_col,
                    created_vars=created_vars,
                )
                cur_col += 1
                child_type = getattr(child, "type", "")
                if child_type == "Entry":  # Entry has a pre label, so occupy 2 columns
                    cur_col += 1
                lines.extend(child_lines)
            lines.append(f"{indent}{row_var} += 1")
            return lines

        return []
