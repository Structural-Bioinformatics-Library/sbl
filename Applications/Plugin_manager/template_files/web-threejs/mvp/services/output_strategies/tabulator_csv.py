from __future__ import annotations
from pathlib import Path
import pandas as pd
import panel as pn
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from mvp.services.output_service import OutputService

from .base import BaseStrategy

class TabulatorCsvStrategy(BaseStrategy):
    """Loads CSV into a Tabulator and decorates first column with tooltip icons from the last column."""
    def can_handle(self, w, fpath: Path | None, post_dir: str) -> bool:
        return isinstance(w, pn.widgets.Tabulator) and (fpath is not None) and (fpath.suffix.lower() == '.csv')

    def _prepare_df_with_row_tooltips(self, df: pd.DataFrame):
        if df is None or df.empty or len(df.columns) < 2:
            return df, {}
        tooltip_series = df.iloc[:, -1].fillna('')
        display_df = df.iloc[:, :-1].copy()
        if display_df.shape[1] == 0:
            return display_df, {}
        first_col = display_df.columns[0]
        new_first_col_values = []
        import html as _html
        for val, tip in zip(display_df[first_col].astype(str), tooltip_series.astype(str)):
            tip_escaped = _html.escape(tip, quote=True)
            val_escaped = _html.escape(val, quote=False)
            new_first_col_values.append(f'<span class="sbl-row-tip" title="{tip_escaped}">ⓘ</span>{val_escaped}')
        display_df[first_col] = new_first_col_values
        formatters = {first_col: {'type': 'html'}}
        return display_df, formatters

    def render(self, service: 'OutputService', w, fpath: Path | None, post_dir: str) -> None:
        if fpath is None:
            return
        try:
            df = pd.read_csv(fpath)
            display_df, formatters = self._prepare_df_with_row_tooltips(df)
            w.value = display_df
            w.formatters = formatters
            w.show_index = False
        except Exception as e:
            w.value = pd.DataFrame([[f'Error: {e}']])
