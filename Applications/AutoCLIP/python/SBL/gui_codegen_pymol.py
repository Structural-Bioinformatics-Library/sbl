"""MVP-oriented PyMOL-integrated code generator for SBL GUI JSON specs.

This module defines GeneratorPyMOL, which renders a parsed GUI schema
into a PyMOL plugin project using pymol.Qt bindings. The generated plugin
uses QDialog and registers via addmenuitemqt in PyMOL's plugin menu.

The generator produces code that uses pymol.Qt instead of PyQt6 directly,
making it compatible with PyMOL's Qt abstraction layer.

Primary API:
- ``GeneratorPyMOL.generate_codes(gui, exe_name, post_script) -> dict[str, str]``
    Returns a dictionary mapping file names to their generated source code.
"""

from __future__ import annotations

from pathlib import Path
import os
import re
from typing import Dict, List, Tuple

from gui_json_schema import GUI, Widget
from gui_panels_generator_pymol import _PanelsGeneratorPyMOL
from gui_widgets_generator_pymol import _WidgetGeneratorPyMOL


##\sbl_add_package_main_class{AutoCLIP, SBL::gui_codegen_pymol::GeneratorPyMOL ,
##                            Converts a JSON GUI specification into runnable source code for PyMOL-integrated plugins.,
##                            Builds the necessary file structure and generates the required code files using pymol.Qt bindings.
##                       }
class GeneratorPyMOL:
    """Render a GUI JSON spec into a PyMOL-integrated plugin project using pymol.Qt."""

    #: Template folder name under Applications/AutoCLIP/template_files.
    TEMPLATE_SUBDIR = "pymol"
    #: Folder of the plugin package inside the template (and the generated project).
    PACKAGE_DIR = ""
    
    def __init__(self, gui: GUI, exe_name: str, post_script: str = "", template_folder: str | Path | None = None, feedback_url: str = ""):
        self.gui = gui
        self.exe_name = exe_name
        self.post_script = post_script
        self.template_folder = template_folder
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
            if _PanelsGeneratorPyMOL._pymol_is_output_widget(widget):
                self.output_widgets.append(widget)
            else:
                self.input_widgets.append(widget)
                
    def generate_codes(self) -> Dict[str, str]:
        """Generate PyMOL-integrated plugin source codes from the GUI schema.

        Returns:
            A dictionary mapping file names to their generated source code.
        """
        if self.template_folder is None:
            self.template_folder = self._set_default_template_folder()
        elif isinstance(self.template_folder, str):
            self.template_folder = Path(self.template_folder)
        print(f"Using {self.TEMPLATE_SUBDIR} template folder: {self.template_folder}")
        config_py = self._set_config_py_file()
        widget_builders_py = self._set_widget_builders_py_file()
        return {
            self._package_path("mvp/config.py"): config_py,
            self._package_path("mvp/ui/widget_builders.py"): widget_builders_py,
        }

    def _package_path(self, relative: str) -> str:
        """Path of a package file relative to the plugin project root."""
        return f"{self.PACKAGE_DIR}/{relative}" if self.PACKAGE_DIR else relative

    def _set_default_template_folder(self) -> Path:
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

        attempted_paths: list[str] = []
        for root in candidate_roots:
            template_path = root / "Applications" / "AutoCLIP" / "template_files" / self.TEMPLATE_SUBDIR
            if template_path.exists():
                return template_path
            attempted_paths.append(str(template_path))

        raise FileNotFoundError(
            "Default template folder not found. Looked in: " + ", ".join(attempted_paths)
        )
    
    def _set_config_py_file(self) -> str:
        config_tpl = (Path(self.template_folder) / self._package_path("mvp/config.py")).read_text(encoding="utf-8")

        def _sub(pat: str, repl: str, text: str) -> str:
            return re.sub(pat, repl, text, flags=re.MULTILINE)
        
        text = config_tpl
        text = _sub(r"(exe_name:\s*str\s*=\s*)'[^']*'", rf"\1'{self.exe_name}'", text)
        text = _sub(r"(post_script:\s*str\s*=\s*)'[^']*'", rf"\1'{self.post_script}'", text)
        text = _sub(r"(window_title:\s*str\s*=\s*)'[^']*'", rf"\1'{self.window_title}'", text)
        text = _sub(
            r"(window_geometry:\s*str\s*=\s*)'[^']*'", rf"\1'{self.window_geometry}'", text
        )
        text = re.sub(
            r"(feedback_url:\s*str\s*=\s*)'[^']*'",
            lambda m: f"{m.group(1)}{self.feedback_url!r}",
            text,
            flags=re.MULTILINE,
        )
        return text
    
    def _set_widget_builders_py_file(self) -> str:
        widgets_builders_tpl = (Path(self.template_folder) / self._package_path("mvp/ui/widget_builders.py")).read_text(
            encoding="utf-8"
        )
        text = widgets_builders_tpl
        text = self._replace_window_dims_in_setup_scrolling(text)
        input_widgets_code = self._generate_input_widgets_code()
        text = self._inject_input_widgets(text, input_widgets_code)
        output_widgets_code = self._generate_output_widgets_code()
        text = self._inject_output_widgets(text, output_widgets_code)
        return text
    
    def _replace_window_dims_in_setup_scrolling(self, text: str) -> str:
        return text

    def _inject_input_widgets(self, text: str, input_codes: str) -> str:
        def repl(_match: re.Match) -> str:
            # return the code literally, even if it contains backslashes
            return input_codes
        text = re.sub(
            r"        # TOGEN: The input widgets need to be built here\n        pass\n*",
            repl,
            text,
        )
        return text
    
    def _generate_input_widgets_code(self) -> str:
        created_vars: set[str] = set()
        input_widgets_lines = []
        for widget in self.input_widgets:
            this_widget_lines = _WidgetGeneratorPyMOL.generate_pymol_widget(
                widget,
                layout_var="parent_frame",
                indent="        ", 
                created_vars=created_vars
            )
            input_widgets_lines.extend(this_widget_lines)
        text = "\n".join(input_widgets_lines)
        text += "\n"
        return text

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
    
    def _generate_output_widgets_code(self) -> str:
        output_widgets_lines = []
        for widget in self.output_widgets:
            wtype = getattr(widget, "type", "")
            this_widget_lines = []
            if wtype == "TextArea":
                this_widget_lines = _PanelsGeneratorPyMOL._pymol_text_area(widget, "parent_frame", indent="        ")
            elif wtype == "ImageView":
                this_widget_lines = _PanelsGeneratorPyMOL._pymol_image_view(widget, "parent_frame", indent="        ")
            elif wtype == "TableView":
                this_widget_lines = _PanelsGeneratorPyMOL._pymol_table_view(widget, "parent_frame", indent="        ")
            elif wtype == "HtmlView":
                this_widget_lines = _PanelsGeneratorPyMOL._pymol_html_view(widget, "parent_frame", indent="        ")
            output_widgets_lines.extend(this_widget_lines)
        text = "\n".join(output_widgets_lines)
        return text
