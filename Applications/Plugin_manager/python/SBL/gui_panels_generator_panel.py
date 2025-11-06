"""Panel panels generator helpers.

This module contains the `_PanelsGeneratorPanel` class which emits Panel web app
source lines for output widgets (TextArea, ImageView, TableView, HtmlView) 
and a scrollable input Frame container. It is imported by
`gui_codegen_Panel.py`.
"""
from __future__ import annotations

from gui_json_schema import Widget

class _PanelsGeneratorPanel:
    @staticmethod
    def _panel_is_output_widget(w: Widget) -> bool:
        """Return whether a widget is an output widget for Panel.

        Args:
            w: Widget instance.
        Returns:
            True if the widget is one of the output types; False otherwise.
        """
        return w.type in {"TextArea", "ImageView", "TableView", "HtmlView"}
        
    @staticmethod
    def _panel_block_textarea(
        widget: Widget,
        pad: str,
        row_start: int,
        row_end: int,
        col_start: int,
        col_end: int,
    ) -> list[str]:
        """Compose a TextArea output widget and register it for refresh.

        The pane uses stretch sizing and a monospaced font. If a file_path is
        provided, it's tracked so the generated app can load the content after
        analysis.

        Args:
            widget: TextArea-like output spec.
            pad: Indentation prefix.
            row_start,row_end,col_start,col_end: Grid region (0-based inclusive/exclusive).

        Returns:
            List of Python source lines.
        """
        var = f"text_output_{row_start}_{row_end}_{col_start}_{col_end}"
        lines = [
            f"{pad}{var} = pn.widgets.TextAreaInput(value='Results will appear here', sizing_mode='stretch_both', styles={{'font-family': 'Consolas, \"Courier New\", monospace'}})"
        ]
        if getattr(widget, "file_path", None):
            lines += [
                f"{pad}{var}.file_path = '{widget.file_path}'",
                f"{pad}output_widgets.append({var})",
            ]
        lines.append(
            f"{pad}self.gspec[{row_start}:{row_end+1}, {col_start}:{col_end+1}] = {var}"
        )
        return lines

    @staticmethod
    def _panel_block_image(
        widget: Widget,
        pad: str,
        row_start: int,
        row_end: int,
        col_start: int,
        col_end: int,
    ) -> list[str]:
        """Compose an image output container and register it for refresh.

        Uses a fixed-size inner PNG pane wrapped by a stretchable column to
        avoid sizing conflicts.

        Args:
            widget: ImageView-like output spec.
            pad: Indentation prefix.
            row_start,row_end,col_start,col_end: Grid region.

        Returns:
            List of Python source lines.
        """
        var = f"img_{row_start}_{row_end}_{col_start}_{col_end}"
        inner = f"{var}_pane"
        lines = [
            f"{pad}{inner} = pn.pane.PNG(None, sizing_mode='fixed', width={getattr(widget,'width',600) or 600}, height={getattr(widget,'height',400) or 400})",
            f"{pad}{var} = pn.Column({inner}, sizing_mode='stretch_both')",
            f"{pad}{var}.img_width = {getattr(widget,'width',600) or 600}",
            f"{pad}{var}.img_height = {getattr(widget,'height',400) or 400}"
        ]
        if getattr(widget, "file_path", None):
            lines += [
                f"{pad}{var}.file_path = '{widget.file_path}'",
                f"{pad}output_widgets.append({var})",
            ]
        lines.append(
            f"{pad}self.gspec[{row_start}:{row_end+1}, {col_start}:{col_end+1}] = {var}"
        )
        return lines

    @staticmethod
    def _panel_block_table(
        widget: Widget,
        pad: str,
        row_start: int,
        row_end: int,
        col_start: int,
        col_end: int,
    ) -> list[str]:
        """Compose a Tabulator table and register as an output widget.

        The generated app expects CSV with a tooltip column at the end, which
        is used to decorate the first column with an info icon.

        Args:
            widget: TableView-like output spec.
            pad: Indentation prefix.
            row_start,row_end,col_start,col_end: Grid region.

        Returns:
            List of Python source lines.
        """
        var = f"table_{row_start}_{row_end}_{col_start}_{col_end}"
        lines = [
            f"{pad}{var} = pn.widgets.Tabulator(pd.DataFrame([['Data will appear here']]), sizing_mode='stretch_both', show_index=False)"
        ]
        if getattr(widget, "file_path", None):
            lines += [
                f"{pad}{var}.file_path = '{widget.file_path}'",
                f"{pad}output_widgets.append({var})",
            ]
        lines.append(
            f"{pad}self.gspec[{row_start}:{row_end+1}, {col_start}:{col_end+1}] = {var}"
        )
        return lines

    @staticmethod
    def _panel_block_html(
        widget: Widget,
        pad: str,
        row_start: int,
        row_end: int,
        col_start: int,
        col_end: int,
    ) -> list[str]:
        """Compose an HTML view: single file or tabbed via files_glob.

        Uses a fixed-size Tabs container to avoid layout stretching. Inner
        HTML panes are sized slightly smaller and scrollable.

        Args:
            widget: HtmlView-like output spec (file_path or files_glob).
            pad: Indentation prefix.
            row_start,row_end,col_start,col_end: Grid region.

        Returns:
            List of Python source lines.
        """
        var = f"html_{row_start}_{row_end}_{col_start}_{col_end}"
        pane_width = getattr(widget, "width", None) or 900
        pane_height = getattr(widget, "height", None) or 700
        has_glob = getattr(widget, "files_glob", None)
        has_file = getattr(widget, "file_path", None)

        lines: list[str] = []
        if has_glob:
            lines.append(f"{pad}{var} = pn.Tabs(sizing_mode='fixed', width={pane_width}, height={pane_height})")
            lines.append(f"{pad}{var}.is_html_view = True")
            lines.append(f"{pad}{var}.files_glob = '{widget.files_glob}'")
            lines.append(f"{pad}output_widgets.append({var})")
        else:
            lines.append(f"{pad}{var} = pn.Tabs(sizing_mode='fixed', width={pane_width}, height={pane_height})")
            lines.append(f"{pad}{var}.is_html_view = True")
            if has_file:
                lines.append(f"{pad}{var}.file_path = '{widget.file_path}'")
            lines.append(f"{pad}output_widgets.append({var})")
        lines.append(
            f"{pad}self.gspec[{row_start}:{row_end+1}, {col_start}:{col_end+1}] = {var}"
        )
        return lines
