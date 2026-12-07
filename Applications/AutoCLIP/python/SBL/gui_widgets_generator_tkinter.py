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

            lines += [
                f"{indent}entry.grid(row={row_var}, column={col+1}, sticky='ew', pady=2)",
            ]
            return lines

        if wtype == "Spinbox":
            var = getattr(
                widget, "widgetvariable", None
            ) or CodeGenerator.sanitize_name(getattr(widget, "label", "spin"))
            label_text = getattr(widget, "label", None) or var
            default = getattr(widget, "defaultvalue", None)
            entry_type = getattr(widget, "entry_type", None)
            lo = getattr(widget, "min", None)
            hi = getattr(widget, "max", None)
            step = getattr(widget, "step", None) or 1
            # Integer spin box only when the step, the lower bound and the
            # parsed default all look like integers: a default rendered as
            # "0.0" means the executable expects a float.
            as_int = (
                float(step).is_integer()
                and (lo is None or float(lo).is_integer())
                and "." not in str(default or "")
            )
            fmt = (lambda v: str(int(v))) if as_int else (lambda v: repr(float(v)))
            if var not in created_vars:
                lines.append(f"{indent}self.vars['{var}'] = tk.StringVar()")
                created_vars.add(var)
            if entry_type:
                lines.append(f"{indent}self.entry_types['{var}'] = '{entry_type}'")
            # Tk needs finite bounds; fall back to a very wide range when the
            # flag is unbounded on one side.
            lo_txt = fmt(lo) if lo is not None else ("-1000000" if as_int else "-1e9")
            hi_txt = fmt(hi) if hi is not None else ("1000000" if as_int else "1e9")
            lines += [
                f"{indent}ttk.Label({parent}, text='{label_text}', font=('Helvetica', 12, 'bold')).grid(row={row_var}, column={col}, sticky='w')",
                f"{indent}_vcmd = ({parent}.register(lambda p: self._validate_numeric(p, as_int={as_int!r})), '%P')",
                f"{indent}spin = ttk.Spinbox({parent}, textvariable=self.vars['{var}'], from_={lo_txt}, to={hi_txt}, increment={fmt(step)}, validate='key', validatecommand=_vcmd)",
            ]
            if default is not None and default != '[]':
                lines.append(f"{indent}self.vars['{var}'].set('{default}')")
            lines += [
                f"{indent}spin.grid(row={row_var}, column={col+1}, sticky='ew', pady=2)",
            ]
            return lines

        if wtype == "Combobox":
            var = getattr(
                widget, "widgetvariable", None
            ) or CodeGenerator.sanitize_name(getattr(widget, "label", "combo"))
            label_text = getattr(widget, "label", None) or var
            default = getattr(widget, "defaultvalue", None)
            entry_type = getattr(widget, "entry_type", None)
            values = list(getattr(widget, "values", None) or [])
            if var not in created_vars:
                lines.append(f"{indent}self.vars['{var}'] = tk.StringVar()")
                created_vars.add(var)
            if entry_type:
                lines.append(f"{indent}self.entry_types['{var}'] = '{entry_type}'")
            values_literal = "[" + ", ".join(repr(str(v)) for v in values) + "]"
            lines += [
                f"{indent}ttk.Label({parent}, text='{label_text}', font=('Helvetica', 12, 'bold')).grid(row={row_var}, column={col}, sticky='w')",
                f"{indent}combo = ttk.Combobox({parent}, textvariable=self.vars['{var}'], values={values_literal}, state='readonly')",
            ]
            # Preselect the default when it is one of the allowed values, so the
            # widget never starts on a value the executable would reject.
            if isinstance(default, str) and default in [str(v) for v in values]:
                lines.append(f"{indent}self.vars['{var}'].set('{default}')")
            elif values:
                lines.append(f"{indent}self.vars['{var}'].set({values_literal}[0])")
            lines += [
                f"{indent}combo.grid(row={row_var}, column={col+1}, sticky='ew', pady=2)",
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
            structure_vars = {
                getattr(c, "widgetvariable", None) or CodeGenerator.sanitize_name(getattr(c, "label", "entry"))
                for c in widget.children
                if getattr(c, "type", "") == "Entry" and getattr(c, "entry_type", None) == "isInputStructure"
            }
            file_dialog_vars = {
                getattr(c, "widgetvariable", None) or sanitize_name(getattr(c, "label", "var"))
                for c in widget.children
                if getattr(c, "type", "") == "Button" and getattr(c, "action", None) == "file_dialog"
            }
            emitted_viewer_btns: set[str] = set()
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
                if child_type in ("Entry", "Combobox", "Spinbox"):  # a pre label makes them occupy 2 columns
                    cur_col += 1
                lines.extend(child_lines)

                emit_var = None
                if child_type == "Button" and getattr(child, "action", None) == "file_dialog":
                    cand = getattr(child, "widgetvariable", None) or sanitize_name(getattr(child, "label", "var"))
                    if cand in structure_vars and cand not in emitted_viewer_btns:
                        emit_var = cand
                elif child_type == "Entry" and getattr(child, "entry_type", None) == "isInputStructure":
                    cand = getattr(child, "widgetvariable", None) or CodeGenerator.sanitize_name(getattr(child, "label", "entry"))
                    if cand not in file_dialog_vars and cand not in emitted_viewer_btns:
                        emit_var = cand
                if emit_var is not None:
                    emitted_viewer_btns.add(emit_var)
                    lines += [
                        f"{indent}if on_select_viewer_model is not None:",
                        f"{indent}    btn = ttk.Button({parent}, text=self.viewer_button_label, command=(lambda v='{emit_var}': on_select_viewer_model(v)))",
                        f"{indent}    btn.grid(row={row_var}, column={cur_col}, sticky='w', pady=2)",
                        f"{indent}    Hovertip(btn, 'Use a structure currently open in VMD', hover_delay=500)",
                    ]
                    cur_col += 1
            lines.append(f"{indent}{row_var} += 1")
            return lines

        return []
