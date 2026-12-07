"""MVP-oriented Panel code generator for SBL GUI JSON specs.

This module defines :class:`GeneratorPanel`, which produces a
Panel application project folder using a template and a parsed GUI JSON schema.
The generated app:

- Uses a GridSpec-based input panel for form widgets.
- Places output widgets into fixed or stretchable panes according to widget
    dimensions, avoiding conflicting sizing parameters.
- Registers output widgets so they can be refreshed after the CLI or optional
    post-analysis step completes.
- Embeds an NGL/Three.js viewer whose session files are served as **static
    files** by Nginx (or the FastAPI launcher) — no per-plugin HTTP server
    subprocess is started.  The viewer iframe points to a public URL such as
    ``/plugins/ngl/<session_id>/index.html``.

Primary API:

- ``GeneratorPanel.generate_codes(gui, exe_name, post_script) -> dict[str, str]``
    Returns a dictionary mapping file names to their generated source code.
"""
from __future__ import annotations

from pathlib import Path
import os
import re
from typing import Dict

from gui_json_schema import GUI
from gui_panels_generator_panel import _PanelsGeneratorPanel
from gui_widgets_generator_panel import _WidgetGeneratorPanel


##\sbl_add_package_main_class{AutoCLIP, SBL::gui_codegen_panel::GeneratorPanel ,
##                            Converts a JSON GUI specification into runnable source code for Panel/Web plugins.,
##                            Builds the necessary file structure and generates the required code files.
##                       }
class GeneratorPanel:
    """Render a GUI JSON spec into a Panel web application project with the MVP pattern."""
    def __init__(self, gui: GUI, exe_name: str, post_script: str = "", template_folder: str | Path | None = None, viewer_type: str = "ngljs", feedback_url: str = ""):
        self.gui = gui
        self.exe_name = exe_name
        self.post_script = post_script
        self.template_folder = template_folder
        self.viewer_type = viewer_type
        self.feedback_url = feedback_url or ""
        self.input_widgets = []
        self.output_widgets = []
        self._build_widgets_catalog()
        self.window_title = getattr(self.gui.window, "title", "SBL GUI") or "SBL GUI"
        self.width = int(getattr(self.gui.window, "width", 1200) or 1200)
        self.height = int(getattr(self.gui.window, "height", 800) or 800)
        self.window_geometry = f"{self.width}x{self.height}"
        
    def _build_widgets_catalog(self) -> None:
        for widget in self.gui.window.children:
            if _PanelsGeneratorPanel._panel_is_output_widget(widget):
                self.output_widgets.append(widget)
            else:
                self.input_widgets.append(widget)
                
    def generate_codes(self) -> Dict[str, str]:
        """Generate Tkinter/VMD plugin source codes from the GUI schema.

        Returns:
            A dictionary mapping file names to their generated source code.
        """
        if self.template_folder is None:
            self.template_folder = self._set_default_template_folder()
        elif isinstance(self.template_folder, str):
            self.template_folder = Path(self.template_folder)
        print(f"Using Panel template folder: {self.template_folder}")
        config_py = self._set_config_py_file()
        widget_builders_py = self._set_widget_builders_py_file()
        return {
            "mvp/config.py": config_py,
            "mvp/ui/widget_builders.py": widget_builders_py,
        }

    def _set_default_template_folder(self) -> Path:
        """Resolve the default template directory, with a CONDA_PREFIX fallback."""

        viewer_dirname = {
            "ngljs": "web-ngljs",
            "threejs": "web-threejs",
        }.get(self.viewer_type)
        if viewer_dirname is None:
            raise ValueError(f"Unsupported viewer_type: {self.viewer_type}")

        candidate_roots: list[Path] = []

        sbl_dir = os.getenv("SBL_DIR", "").strip()
        if sbl_dir:
            candidate_roots.append(Path(sbl_dir))

        conda_prefix = os.getenv("CONDA_PREFIX", "").strip()
        if conda_prefix:
            candidate_roots.append(Path(conda_prefix) / "share" / "SBL")

        if not candidate_roots:
            raise EnvironmentError(
                "SBL_DIR environment variable is not set and no CONDA_PREFIX fallback was found."
            )

        attempted_paths = []
        for root in candidate_roots:
            template_path = root / "Applications" / "AutoCLIP" / "template_files" / viewer_dirname
            if template_path.exists():
                return template_path
            attempted_paths.append(str(template_path))

        raise FileNotFoundError(
            "Default template folder not found. Looked in: " + ", ".join(attempted_paths)
        )
    
    def _set_config_py_file(self) -> str:
        config_tpl = (Path(self.template_folder) / "mvp" / "config.py").read_text(encoding="utf-8")

        def _sub(pat: str, repl: str, text: str) -> str:
            return re.sub(pat, repl, text, flags=re.MULTILINE)
        
        text = config_tpl
        text = _sub(r"(exe_name:\s*str\s*=\s*)'[^']*'", rf"\1'{self.exe_name}'", text)
        text = _sub(r"(post_script:\s*str\s*=\s*)'[^']*'", rf"\1'{self.post_script}'", text)
        text = re.sub(
            r"(feedback_url:\s*str\s*=\s*)'[^']*'",
            lambda m: f"{m.group(1)}{self.feedback_url!r}",
            text,
            flags=re.MULTILINE,
        )
        
        return text
    
    def _set_widget_builders_py_file(self) -> str:
        widgets_builders_tpl = (Path(self.template_folder) / "mvp" / "ui" / "widget_builders.py").read_text(
            encoding="utf-8"
        )
        text = widgets_builders_tpl
        text = self._replace_window_dims_in_setup_scrolling(text)
        build_input_widgets_code = self._generate_input_widgets_code()
        text = self._inject_input_widgets(text, build_input_widgets_code)
        place_input_widgets_code = self._place_input_widgets_code()
        text = self._inject_input_widgets_placement(text, place_input_widgets_code)
        build_output_widgets_code = self._generate_output_widgets_code()
        text = self._inject_output_widgets(text, build_output_widgets_code)
        place_output_widgets_code = self._place_output_widgets_code()
        text = self._inject_output_widgets_placement(text, place_output_widgets_code)
        return text
    
    def _replace_window_dims_in_setup_scrolling(self, text: str) -> str:
        return text

    def _inject_input_widgets(self, text: str, input_codes: str) -> str:
        def repl(_match: re.Match) -> str:
            # return the code literally, even if it contains backslashes
            return input_codes
        text = re.sub(
            r"        # TOGEN: The input widgets need to be built here\n",
            repl,
            text,
        )
        return text

    def _inject_input_widgets_placement(self, text: str, placement_codes: str) -> str:
        text = re.sub(
            r"        # TOGEN: The input widgets need to be placed here\n",
            placement_codes,
            text,
        )
        return text

    def _generate_input_widgets_code(self) -> str:
        created_vars: set[str] = set()
        input_widgets_lines = []
        for widget in self.input_widgets:
            this_widget_lines = _WidgetGeneratorPanel.generate_panel_widget(widget, pad="        ")
            input_widgets_lines.extend(this_widget_lines)
        text = "\n".join(input_widgets_lines)
        return text
    
    def _place_input_widgets_code(self) -> str:
        return ""

    def _inject_output_widgets(self, text: str, output_codes: str) -> str:
        def repl(_match: re.Match) -> str:
            # return the code literally, even if it contains backslashes
            return output_codes
        text = re.sub(
            r"        # TOGEN: The output widgets need to be built here\n",
            repl,
            text,
        )
        return text
    
    def _inject_output_widgets_placement(self, text: str, placement_codes: str) -> str:
        text = re.sub(
            r"        # TOGEN: The output widgets need to be placed here\n",
            placement_codes,
            text,
        )
        return text

    def _generate_output_widgets_code(self) -> str:
        output_widgets_lines = []
        for widget in self.output_widgets:
            wtype = getattr(widget, "type", "")
            this_widget_lines = []
            if wtype == "TextArea":
                this_widget_lines = _PanelsGeneratorPanel._panel_block_textarea(widget, pad="        ", row_start=widget.row_start, row_end=widget.row_end, col_start=widget.col_start, col_end=widget.col_end)
            elif wtype == "ImageView":
                this_widget_lines = _PanelsGeneratorPanel._panel_block_image(widget, pad="        ", row_start=widget.row_start, row_end=widget.row_end, col_start=widget.col_start, col_end=widget.col_end)
            elif wtype == "TableView":
                this_widget_lines = _PanelsGeneratorPanel._panel_block_table(widget, pad="        ", row_start=widget.row_start, row_end=widget.row_end, col_start=widget.col_start, col_end=widget.col_end)
            elif wtype == "HtmlView":
                this_widget_lines = _PanelsGeneratorPanel._panel_block_html(widget, pad="        ", row_start=widget.row_start, row_end=widget.row_end, col_start=widget.col_start, col_end=widget.col_end)
            output_widgets_lines.extend(this_widget_lines)
        text = "\n".join(output_widgets_lines)
        return text
    
    def _place_output_widgets_code(self) -> str:
        return ""
