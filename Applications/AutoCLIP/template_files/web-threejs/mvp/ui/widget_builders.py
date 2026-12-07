from __future__ import annotations
import uuid
import panel as pn
import pandas as pd


class WidgetBuilder:
    """Object-oriented builder for input/output widgets and layout assembly."""

    def __init__(self, sizing_mode: str = 'stretch_both') -> None:
        self.sizing_mode = sizing_mode
        self.gspec = pn.GridSpec(sizing_mode=self.sizing_mode)

    def build_input_widgets(self) -> tuple[dict, pn.GridSpec]:
        """Create input widgets and return (created_widgets, layout_grid)."""
        created_widgets: dict[str, pn.widgets.Widget] = {}

        # TOGEN: The input widgets need to be built here
        # Provide a default empty input panel so imports/linting succeed.
        input_panel = self.gspec
        return created_widgets, input_panel

    def build_output_widgets(self) -> tuple[list, dict]:
        """Create output widgets list and a mapping for placement info if needed."""
        output_widgets: list = []
        placement: dict[str, tuple[slice, slice]] = {}

        # TOGEN: The output widgets need to be built here

        return output_widgets, placement

    def assemble_layout(self, input_grid: pn.GridSpec, outputs: list, placement: dict, viewer_public_url: str) -> tuple[pn.GridSpec, pn.pane.HTML, str]:
        """Assemble the full GridSpec with inputs and outputs, and create viewer iframe.

        Parameters
        ----------
        viewer_public_url:
            Full public URL to the viewer ``index.html``.

        Returns: (gspec, viewer_iframe, viewer_iframe_url)
        """

        # TOGEN: The input widgets need to be placed here

        # TOGEN: The output widgets need to be placed here

        viewer_iframe_url = viewer_public_url
        viewer_iframe = pn.pane.HTML(
            f'<iframe id="geom_frame" src="{viewer_iframe_url}" width="800" height="600"></iframe>',
            width=800, height=600
        )

        return self.gspec, viewer_iframe, viewer_iframe_url
