"""Tkinter panels generator helpers.

This module contains the `_PanelsGeneratorTkinter` class which emits Tkinter
source lines for absolute-positioned output widgets (TextArea, ImageView,
TableView, HtmlView) and a scrollable input Frame container. It is imported by
`gui_codegen_Tkinter.py`.
"""
from __future__ import annotations

from gui_json_schema import Widget
from gui_codegen_utils import generate_unique_id


class _PanelsGeneratorTkinter:
    @staticmethod
    def _tk_is_output_widget(w: Widget) -> bool:
        """Return whether a widget is an output widget for Tkinter.

        Args:
            w: Widget instance.
        Returns:
            True if the widget is one of the output types; False otherwise.
        """
        return w.type in {"TextArea", "ImageView", "TableView", "HtmlView"}
        
    @staticmethod
    def _tk_has_absolute_positioning(w: Widget) -> bool:
        """Return whether a widget defines absolute geometry.

        Args:
            w: Widget instance expected to have ``x``, ``y``, ``width``,
               and ``height`` attributes.

        Returns:
            True if all four geometry attributes are present and not None;
            False otherwise.
        """
        return all(
            getattr(w, k, None) is not None for k in ("x", "y", "width", "height")
        )

    @staticmethod
    def _tk_place_line(var: str, w: Widget, indent: str) -> str:
        """Compose a Tkinter ``.place(...)`` call for an absolute widget.

        Args:
            var: Name of the Tkinter widget variable in the emitted code.
            w: Widget providing ``x``, ``y``, ``width``, and ``height``.
            indent: Indentation prefix for the emitted code line.

        Returns:
            A single code line string that places the widget with the given
            geometry using the ``place`` geometry manager.
        """
        return (
            f"{indent}{var}.place(x={w.x}, y={w.y}, width={w.width}, height={w.height})"
        )

    @staticmethod
    def _tk_abs_text_area(widget: Widget, parent: str, indent: str) -> list[str]:
        """Emit code for a read-only ``tk.Text`` placed absolutely.

        Behavior:
        - Applies a monospaced style helper.
        - If ``file_path`` is provided, registers the widget as an output
          consumer in the generated program.
        - Adds an entry to ``self.resizable_widgets`` for proportional resizing.

        Args:
            widget: TextArea-like spec with absolute geometry.
            parent: Name of the parent Tk widget variable.
            indent: Indentation to prepend to each emitted line.

        Returns:
            A list of Python source lines implementing the widget.
        """
        var = f"text_area_{generate_unique_id()}"
        lines = [
            f"{indent}{var} = tk.Text(parent_frame, wrap='word', state='disabled')",
            f"{indent}{var}.insert('1.0', 'Results will appear here after running the analysis.')",
            f"{indent}{var}.configure(state='disabled', font=mono_font)",
        ]
        if getattr(widget, "file_path", None):
            lines += [
                f"{indent}{var}.file_path = r'{widget.file_path}'",
                f"{indent}if not hasattr(self, 'output_widgets'): self.output_widgets = []",
                f"{indent}self.output_widgets.append({var})",
            ]
        lines.append(_PanelsGeneratorTkinter._tk_place_line(var, widget, indent))

        lines += [
            f"{indent}# Store text area for resizing",
            f"{indent}self.resizable_widgets.append({{",
            f"{indent}    'widget': {var},",
            f"{indent}    'orig_x': {widget.x}, 'orig_y': {widget.y}, 'orig_width': {widget.width}, 'orig_height': {widget.height}",
            f"{indent}}})",
        ]
        return lines

    @staticmethod
    def _tk_abs_image_view(widget: Widget, parent: str, indent: str) -> list[str]:
        """Emit code for an image display placeholder with absolute placement.

        The generated program will load PNG/PDF files into this widget and
        attach a scrollbar when necessary. If ``file_path`` is set, the widget
        is registered for automatic refresh and constrained using ``max_width``
        and ``max_height`` derived from the geometry.

        Args:
            widget: ImageView spec with absolute geometry.
            parent: Name of the parent Tk widget variable.
            indent: Indentation to prepend to each emitted line.

        Returns:
            A list of Python source lines implementing the widget.
        """
        var = f"image_view_{generate_unique_id()}"
        lines = [
            f"{indent}{var} = ttk.Label(parent_frame, text='Interactive image will appear here')",
            f"{indent}{var}.configure(relief='solid', borderwidth=1)",
        ]
        if getattr(widget, "file_path", None):
            lines += [
                f"{indent}{var}.file_path = r'{widget.file_path}'",
                f"{indent}{var}.max_width = {getattr(widget, 'width', 600) or 600}",
                f"{indent}{var}.max_height = {getattr(widget, 'height', 400) or 400}",
                f"{indent}if not hasattr(self, 'output_widgets'): self.output_widgets = []",
                f"{indent}self.output_widgets.append({var})",
            ]
        lines.append(_PanelsGeneratorTkinter._tk_place_line(var, widget, indent))

        lines += [
            f"{indent}# Store image view for resizing",
            f"{indent}self.resizable_widgets.append({{",
            f"{indent}    'widget': {var},",
            f"{indent}    'orig_x': {widget.x}, 'orig_y': {widget.y}, 'orig_width': {widget.width}, 'orig_height': {widget.height}",
            f"{indent}}})",
        ]
        return lines

    @staticmethod
    def _tk_abs_table_view(widget: Widget, parent: str, indent: str) -> list[str]:
        """Emit code for a ``ttk.Treeview`` table placeholder with absolute placement.

        When ``file_path`` is provided, the generated code will populate the
        table from a CSV at refresh time. The last column is interpreted as a
        tooltip for the first column entries.

        Args:
            widget: TableView spec with absolute geometry.
            parent: Name of the parent Tk widget variable.
            indent: Indentation to prepend to each emitted line.

        Returns:
            A list of Python source lines implementing the widget.
        """
        var = f"table_view_{generate_unique_id()}"
        lines = [
            f"{indent}{var} = ttk.Treeview(parent_frame)",
            f"{indent}{var}['columns'] = ('Value',)",
            f"{indent}{var}.heading('#0', text='Property')",
            f"{indent}{var}.heading('Value', text='Value')",
            f"{indent}{var}.column('#0', width=150)",
            f"{indent}{var}.insert('', 'end', text='Loading...', values=('Results will appear after analysis.',))",
        ]
        if getattr(widget, "file_path", None):
            lines += [
                f"{indent}{var}.file_path = r'{widget.file_path}'",
                f"{indent}if not hasattr(self, 'output_widgets'): self.output_widgets = []",
                f"{indent}self.output_widgets.append({var})",
            ]
        lines.append(_PanelsGeneratorTkinter._tk_place_line(var, widget, indent))

        lines += [
            f"{indent}# Store table for resizing",
            f"{indent}self.resizable_widgets.append({{",
            f"{indent}    'widget': {var},",
            f"{indent}    'orig_x': {widget.x}, 'orig_y': {widget.y}, 'orig_width': {widget.width}, 'orig_height': {widget.height}",
            f"{indent}}})",
        ]
        return lines

    @staticmethod
    def _tk_abs_frame(widget: Widget, parent: str, indent: str) -> list[str]:
        """Emit a scrollable container (Canvas + inner Frame) with absolute placement.

        The container uses a Canvas to provide both horizontal and vertical
        scrolling for its inner Frame. Children in ``widget.children`` are
        rendered inside the inner Frame using the grid-based helpers.

        Args:
            widget: Frame spec with absolute geometry and optional children.
            parent: Name of the parent Tk widget variable.
            indent: Indentation to prepend to each emitted line.

        Returns:
            A list of Python source lines implementing the scrollable frame and
            all of its children.
        """
        uid = generate_unique_id()
        container, canvas = f"frame_container_{uid}", f"canvas_{uid}"
        scroll_y, scroll_x = f"scroll_y_{uid}", f"scroll_x_{uid}"
        inner = f"frame_inner_{uid}"
        lines = [
            f"{indent}{container} = ttk.Frame(parent_frame)",
            f"{indent}{canvas} = tk.Canvas({container})",
            f"{indent}{scroll_y} = ttk.Scrollbar({container}, orient='vertical', command={canvas}.yview)",
            f"{indent}{scroll_x} = ttk.Scrollbar({container}, orient='horizontal', command={canvas}.xview)",
            f"{indent}{canvas}.configure(yscrollcommand={scroll_y}.set, xscrollcommand={scroll_x}.set)",
            f"{indent}{canvas}.grid(row=0, column=0, sticky='nsew')",
            f"{indent}{scroll_y}.grid(row=0, column=1, sticky='ns')",
            f"{indent}{scroll_x}.grid(row=1, column=0, sticky='ew')",
            f"{indent}{container}.grid_rowconfigure(0, weight=1)",
            f"{indent}{container}.grid_columnconfigure(0, weight=1)",
            f"{indent}{inner} = ttk.Frame({canvas})",
            f"{indent}{canvas}.create_window((0, 0), window={inner}, anchor='nw')",
            f"{indent}def on_configure_{uid}(event):",
            f"{indent}    {canvas}.configure(scrollregion={canvas}.bbox('all'))",
            f"{indent}{inner}.bind('<Configure>', on_configure_{uid})",
            _PanelsGeneratorTkinter._tk_place_line(container, widget, indent),
            f"{indent}grid_row_{uid} = 0",
        ]

        lines += [
            f"{indent}# Store input panel for resizing",
            f"{indent}self.resizable_widgets.append({{",
            f"{indent}    'widget': {container},",
            f"{indent}    'orig_x': {widget.x}, 'orig_y': {widget.y}, 'orig_width': {widget.width}, 'orig_height': {widget.height}",
            f"{indent}}})",
        ]

        from gui_widgets_generator_tkinter import _WidgetGeneratorTkinter

        for child in getattr(widget, "children", []) or []:
            lines.extend(
                _WidgetGeneratorTkinter.generate_tkinter_widget(
                    child,
                    parent=inner,
                    indent=indent,
                    row_var=f"grid_row_{uid}",
                    created_vars=set(),
                )
            )
        return lines

    @staticmethod
    def _tk_abs_html_view(widget: Widget, parent: str, indent: str) -> list[str]:
        """Emit an HTML viewer container with absolute positioning.

        The generated program prefers ``tkinterweb.HtmlFrame`` when available
        and supports either a single HTML file via ``file_path`` or multiple via
        ``files_glob``. The container is registered as an output widget and
        participates in proportional resizing.

        Args:
            widget: HtmlView spec with ``file_path`` and/or ``files_glob``.
            parent: Name of the parent Tk widget variable.
            indent: Indentation to prepend to each emitted line.

        Returns:
            A list of Python source lines implementing the HTML container.
        """
        uid = generate_unique_id()
        var = f"html_view_{uid}"
        lines = [
            f"{indent}{var} = tk.Frame({parent})",
            f"{indent}{var}.configure(relief='solid', borderwidth=1, bg='white')",
            f"{indent}{var}.is_html_view = True",
        ]
        # Support either single file_path or a glob pattern (files_glob) for multiple HTML files
        if getattr(widget, 'file_path', None):
            lines += [f"{indent}{var}.file_path = r'{widget.file_path}'"]
        if getattr(widget, 'files_glob', None):
            lines += [f"{indent}{var}.files_glob = r'{widget.files_glob}'"]
        lines += [
            f"{indent}if not hasattr(self, 'output_widgets'): self.output_widgets = []",
            f"{indent}self.output_widgets.append({var})",
            _PanelsGeneratorTkinter._tk_place_line(var, widget, indent),
            f"{indent}# Store HTML view for resizing",
            f"{indent}self.resizable_widgets.append({{",
            f"{indent}    'widget': {var},",
            f"{indent}    'orig_x': {widget.x}, 'orig_y': {widget.y}, 'orig_width': {widget.width}, 'orig_height': {widget.height}",
            f"{indent}}})",
        ]
        return lines
