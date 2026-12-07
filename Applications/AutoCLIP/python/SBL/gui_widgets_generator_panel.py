"""Helper to emit Panel widget code lines from GUI schema widgets.
"""
from __future__ import annotations

from gui_json_schema import Widget
from gui_panels_generator_panel import _PanelsGeneratorPanel
from gui_codegen_utils import sanitize_name


class _WidgetGeneratorPanel:
    @staticmethod
    def generate_panel_widget(widget: Widget, pad: str) -> list[str]:
        """Dispatch a single widget to a Panel block builder.

        Routes by type and composes the appropriate code lines, translating
        1-based grid coordinates from the schema to 0-based indices.

        Args:
            widget: Widget spec to render.
            pad: Indentation prefix.

        Returns:
            List of Python source lines for the widget.
        """
        t = getattr(widget, "type", "")
        row_start = getattr(widget, "row_start", -1) or -1
        col_start = getattr(widget, "col_start", -1) or -1
        row_end = getattr(widget, "row_end", -1) or -1
        col_end = getattr(widget, "col_end", -1) or -1
        row_start -= 1
        row_end -= 1
        col_start -= 1
        col_end -= 1
        width = getattr(widget, "width", -1) or -1
        height = getattr(widget, "height", -1) or -1
        if t == "Label":
            return _WidgetGeneratorPanel._panel_block_label(widget, pad)
        if t == "Entry":
            return _WidgetGeneratorPanel._panel_block_entry(widget, pad)
        if t == "Button" and getattr(widget, "action", None) == "run_command":
            return _WidgetGeneratorPanel._panel_block_button_run(widget, pad)
        if t == "Button" and getattr(widget, "action", None) == "update_analysis":
            return _WidgetGeneratorPanel._panel_block_button_update(widget, pad)
        if t == "Button" and getattr(widget, "action", None) == "load_file_to_viewer":
            return _WidgetGeneratorPanel._panel_block_button_load(widget, pad)
        if t == "Spinbox":
            return _WidgetGeneratorPanel._panel_block_spinbox(widget, pad)
        if t == "Combobox":
            return _WidgetGeneratorPanel._panel_block_combobox(widget, pad)
        if t == "Checkbox":
            return _WidgetGeneratorPanel._panel_block_checkbox(widget, pad)
        if t == "TextArea":
            return _PanelsGeneratorPanel._panel_block_textarea(
                widget, pad, row_start, row_end, col_start, col_end
            )
        if t == "ImageView":
            return _PanelsGeneratorPanel._panel_block_image(
                widget, pad, row_start, row_end, col_start, col_end
            )
        if t == "TableView":
            return _PanelsGeneratorPanel._panel_block_table(
                widget, pad, row_start, row_end, col_start, col_end
            )
        if t == "HtmlView":
            return _PanelsGeneratorPanel._panel_block_html(
                widget, pad, row_start, row_end, col_start, col_end
            )
        if t == "Frame":
            lines: list[str] = []
            if row_start != -2:  # this is the input panel
                lines += [
                    f"        input_row_index = 0",
                    f"        input_panel = pn.GridSpec(sizing_mode='stretch_both')"
                ]
                for c in getattr(widget, "children", []) or []:
                    lines += _WidgetGeneratorPanel.generate_panel_widget(c, pad)
                    lines += ["        input_row_index += 1"]
                lines += [
                    f"        self.gspec[{row_start}:{row_end+1}, {col_start}:{col_end+1}] = input_panel"
                ]
            else:
                for c in getattr(widget, "children", []) or []:
                    lines += _WidgetGeneratorPanel.generate_panel_widget(c, pad)
            return lines
        return []
    
    @staticmethod
    def _panel_block_label(widget: Widget, pad: str) -> list[str]:
        """Compose Markdown or TooltipIcon lines for a Label widget.

        Info-only labels (ⓘ/ℹ️/?) become tooltip icons. Bold style uses a
        Markdown header prefix. Returns code lines to place the element into
        the input grid.

        Args:
            widget: Label-like widget spec.
            pad: Indentation prefix for emitted lines.

        Returns:
            List of Python source lines.
        """
        text = getattr(widget, "label", "") or ""
        hint = getattr(widget, "hint", None)
        style = "## " if getattr(widget, "style", None) == "bold" else ""
        if hint and text.strip() in {"ⓘ", "ℹ️", "?"}:
            return [
                f"{pad}input_panel[input_row_index, 3] = pn.widgets.TooltipIcon(value={repr(hint)})"
            ]
        return [
            f"{pad}input_panel[input_row_index, 3] = pn.pane.Markdown('{style}{text}')"
        ]

    @staticmethod
    def _panel_block_entry(widget: Widget, pad: str) -> list[str]:
        """Compose TextInput or FileInput block lines with a label.

        - Output-directory flags get a default f-string to a unique /tmp path.
        - File-like labels become FileInput to support uploads; the generated
          app writes the upload to a temporary file before invoking the CLI.

        Args:
            widget: Entry-like widget spec.
            pad: Indentation prefix for emitted lines.

        Returns:
            List of Python source lines.
        """
        raw = getattr(widget, "widgetvariable", None) or getattr(
            widget, "label", "entry"
        )
        var = sanitize_name(raw)
        label = getattr(widget, "label", None) or raw
        defaultvalue = getattr(widget, "defaultvalue", None) or ""
        if label == "--directory-output" or label == "--output-dir" or "--odir" in label or "--odpath" in label:
            defaultvalue = "f'/tmp/run_{uuid.uuid4()}'"
        if "file" not in label and "fpath" not in label and "fname" not in label:
            if defaultvalue is None or defaultvalue == '[]':
                pass
            elif defaultvalue:
                # Handle different default value types for Panel TextInput
                if isinstance(defaultvalue, str) and (defaultvalue.startswith("f'") or defaultvalue.startswith('f"')):
                    # f-string, use as-is
                    lines = [f"{pad}{var} = pn.widgets.TextInput(value={defaultvalue})"]
                elif isinstance(defaultvalue, (int, float)):
                    # Numbers need to be converted to strings
                    lines = [f"{pad}{var} = pn.widgets.TextInput(value=str({defaultvalue}))"]
                elif isinstance(defaultvalue, str) and not (defaultvalue.startswith("'") or defaultvalue.startswith('"')):
                    # Unquoted string, add quotes
                    lines = [f"{pad}{var} = pn.widgets.TextInput(value='{defaultvalue}')"]
                else:
                    # Everything else (quoted strings, variables), convert to string to be safe
                    lines = [f"{pad}{var} = pn.widgets.TextInput(value=str({defaultvalue}))"]
            else:
                lines = [f"{pad}{var} = pn.widgets.TextInput()"]
        else:
            lines = [f"{pad}{var} = pn.widgets.FileInput(name={label!r})"]
        lines += [
            f"{pad}created_widgets['{var}'] = {var}",
            f"{pad}input_panel[input_row_index, 0] = pn.widgets.StaticText(name={label.lstrip('-').replace('-', ' ')!r})",
            f"{pad}input_panel[input_row_index, 1:3] = {var}",
        ]
        return lines

    @staticmethod
    def _panel_block_button_run(widget: Widget, pad: str) -> list[str]:
        """Compose a single Run button; subsequent Run buttons are ignored.

        Args:
            widget: Button spec.
            pad: Indentation prefix.

        Returns:
            List of Python source lines.
        """
        button_name = getattr(widget, "label", "Run")
        button_name = button_name.rstrip("ⓘ")
        lines = [
            f"{pad}run_btn = pn.widgets.Button(name='{button_name}', button_type='primary')",
            f"{pad}created_widgets['run_btn'] = run_btn",
            f"{pad}input_panel[input_row_index, :3] = run_btn",
        ]
        hint = getattr(widget, "hint", None)
        if hint:
            lines.append(
                f"{pad}input_panel[input_row_index, 3] = pn.widgets.TooltipIcon(value={repr(hint)})"
            )
        return lines

    @staticmethod
    def _panel_block_button_update(widget: Widget, pad: str) -> list[str]:
        """Compose a single Update button; subsequent Update buttons are ignored.

        Args:
            widget: Button spec.
            pad: Indentation prefix.
            state: Mutable dict tracking if update button already added.

        Returns:
            List of Python source lines.
        """
        button_name = getattr(widget, "label", "Update")
        button_name = button_name.rstrip("ⓘ")
        lines = [
            f"{pad}update_btn = pn.widgets.Button(name='{button_name}', button_type='default')",
            f"{pad}created_widgets['update_btn'] = update_btn",
            f"{pad}input_panel[input_row_index, :3] = update_btn",
        ]
        hint = getattr(widget, "hint", None)
        if hint:
            lines.append(
                f"{pad}input_panel[input_row_index, 3] = pn.widgets.TooltipIcon(value={repr(hint)})"
            )
        return lines

    @staticmethod
    def _panel_block_button_load(widget: Widget, pad: str) -> list[str]:
        """Compose a Load button (multiple allowed)."""
        btn_label = getattr(widget, "label", "Load").rstrip("ⓘ")
        raw = getattr(widget, "widgetvariable", "") or ""
        safe = sanitize_name(raw)
        key = f"load_btn_{safe}"
        return [
            f"{pad}{key} = pn.widgets.Button(name='{btn_label}', button_type='default')",
            f"{pad}created_widgets['{key}'] = {key}",
            f"{pad}input_panel[input_row_index, 4] = {key}",
        ]



    @staticmethod
    def _panel_block_spinbox(widget: Widget, pad: str) -> list[str]:
        """Compose a numeric spin box block and place it in the input grid.

        Bounds and increment come from the "isSpin:" entry type of
        selected_flags.txt; an integer step yields an IntInput.

        Args:
            widget: Spinbox spec.
            pad: Indentation prefix for emitted lines.

        Returns:
            List of Python source lines.
        """
        raw = getattr(widget, "widgetvariable", None) or getattr(
            widget, "label", "spinbox"
        )
        var = sanitize_name(raw)
        label = getattr(widget, "label", None) or raw
        lo = getattr(widget, "min", None)
        hi = getattr(widget, "max", None)
        step = getattr(widget, "step", None) or 1
        default = getattr(widget, "defaultvalue", None)
        # A default rendered as "0.0" means the executable expects a float.
        as_int = (
            float(step).is_integer()
            and (lo is None or float(lo).is_integer())
            and "." not in str(default or "")
        )
        cls = "IntInput" if as_int else "FloatInput"
        cast = int if as_int else float

        args = [f"name='{label}'", f"step={cast(step)!r}"]
        if lo is not None:
            args.append(f"start={cast(lo)!r}")
        if hi is not None:
            args.append(f"end={cast(hi)!r}")
        if default is not None and default != "[]":
            try:
                args.append(f"value={cast(float(default))!r}")
            except (TypeError, ValueError):
                pass

        return [
            f"{pad}{var} = pn.widgets.{cls}({', '.join(args)})",
            f"{pad}created_widgets['{var}'] = {var}",
            f"{pad}input_panel[input_row_index, 0:3] = {var}",
        ]

    @staticmethod
    def _panel_block_combobox(widget: Widget, pad: str) -> list[str]:
        """Compose a drop-down list block and place it in the input grid.

        Values come from the "values" key of the widget spec, fed by the
        "isChoice:" entry type of selected_flags.txt.

        Args:
            widget: Combobox spec.
            pad: Indentation prefix for emitted lines.

        Returns:
            List of Python source lines.
        """
        raw = getattr(widget, "widgetvariable", None) or getattr(
            widget, "label", "combobox"
        )
        var = sanitize_name(raw)
        label = getattr(widget, "label", None) or raw
        values = [str(v) for v in (getattr(widget, "values", None) or [])]
        defaultvalue = getattr(widget, "defaultvalue", None)

        options_literal = "[" + ", ".join(repr(v) for v in values) + "]"
        # Preselect the default only when it is one of the allowed values, so
        # the widget never starts on a value the executable would reject.
        if isinstance(defaultvalue, str) and defaultvalue in values:
            value_arg = f", value={defaultvalue!r}"
        else:
            value_arg = ""

        return [
            f"{pad}{var} = pn.widgets.Select(name='{label}', options={options_literal}{value_arg})",
            f"{pad}created_widgets['{var}'] = {var}",
            f"{pad}input_panel[input_row_index, 0:3] = {var}",
        ]

    @staticmethod
    def _panel_block_checkbox(widget: Widget, pad: str) -> list[str]:
        """Compose a Checkbox block and place it in the input grid.

        Args:
            widget: Checkbox spec.
            pad: Indentation prefix for emitted lines.

        Returns:
            List of Python source lines.
        """
        var = getattr(widget, "widgetvariable", None) or getattr(
            widget, "label", "checkbox"
        )
        var = sanitize_name(var)
        label = getattr(widget, "label", "")
        defaultvalue = getattr(widget, "defaultvalue", None)

        value_arg = ""
        if defaultvalue is not None and defaultvalue != "[]":
            if isinstance(defaultvalue, str):
                low = defaultvalue.lower()
                value = low in {"1", "true", "yes", "on", "y", "t"}
            else:
                value = bool(defaultvalue)
            value_arg = f", value={str(value)}"

        return [
            f"{pad}{var} = pn.widgets.Checkbox(name='{label}'{value_arg})",
            f"{pad}created_widgets['{var}'] = {var}",
            f"{pad}input_panel[input_row_index, 0:3] = {var}",
        ]
