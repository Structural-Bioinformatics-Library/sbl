"""ChimeraX tool window hosting the generated SBL plugin widget."""

from chimerax.core.tools import ToolInstance


class SBLPluginTool(ToolInstance):
    SESSION_ENDURING = False
    SESSION_SAVE = False

    def __init__(self, session, tool_name):
        super().__init__(session, tool_name)
        from chimerax.ui import MainToolWindow
        from Qt.QtWidgets import QVBoxLayout
        from .gui import PluginWidget

        self.display_name = tool_name
        self.tool_window = MainToolWindow(self)
        parent = self.tool_window.ui_area
        layout = QVBoxLayout(parent)
        layout.setContentsMargins(0, 0, 0, 0)
        self.plugin_widget = PluginWidget(session, parent)
        layout.addWidget(self.plugin_widget)
        # Floating window sized from PluginWidget.sizeHint (the designed window size)
        self.tool_window.manage(placement=None)
        self.tool_window.shown = True

    def delete(self):
        # Stop a running analysis when the tool window is closed
        try:
            self.plugin_widget.shutdown()
        except Exception:
            pass
        super().delete()
