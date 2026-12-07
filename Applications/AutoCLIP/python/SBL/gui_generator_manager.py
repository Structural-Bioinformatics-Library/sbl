"""
End-to-end workflow for transforming a Qt Designer `.ui` file and a set of CLI
parameters into a complete, runnable GUI/plugin project (MVP architecture).

This module coordinates the full generation pipeline:

1) UI → JSON layout
   Convert the `.ui` file into an internal JSON representation capturing window
   geometry, widget positions, and user-named placeholders.

2) CLI → Input panel injection
   Inspect the target executable (`<exe> --help`) and parse a curated list of
   CLI flags. Insert GUI controls (entries, checkboxes, buttons) into the JSON
   specification according to the selected flags file.
   Optionally, incorporate `update_area_flags.txt` to designate parameters that
   trigger incremental GUI refresh or post-analysis updates.

3) JSON → GUI plugin project
   Generate the final GUI code and directory layout for the requested GUI
   framework:
       - PyQt6 (PyMOL plugin)
       - Tkinter (VMD plugin)
       - Panel (web UI with NGL.js or Three.js back-end)
   Template files are copied, then patched with the generated GUI source code.

This ensures a reproducible, automated UI-generation pipeline for scientific CLI
tools, enabling hybrid computational workflows and GUI deployment across desktop
and web contexts.
"""

from pathlib import Path
import os
from typing import Dict

from gui_codegen import CodeGenerator
from gui_ui2json import UiToJsonConverter
from gui_ui2json_input_panel import GUIInputPanelJsonGenerator
from gui_ui2json_update_panel import GUIUpdatePanelJsonGenerator


##\sbl_add_package_main_class{AutoCLIP, SBL::gui_generator_manager::GUIGeneratorManager ,
##                            Execute the full UI-to-GUI-plugin pipeline for a chosen framework.,
##                            Orchestrates the entire process of converting a Qt Designer `.ui` file and a set of CLI parameters into a complete\, runnable GUI/plugin project for a specific framework (e.g.\, PyQt\, Tkinter\, Panel).
##                       }
class GUIGeneratorManager:
    """
    Execute the full UI-to-GUI-plugin pipeline for a chosen framework.

    Components orchestrated:
      • UiToJsonConverter
          Parse Qt `.ui` geometry and widget hierarchy → JSON skeleton.

      • GUIInputPanelJsonGenerator
          Parse `<exe> --help` and selected flags → add input controls to JSON.

      • GUIUpdatePanelJsonGenerator (optional)
          Inject update-area controls (for dynamic refresh logic).

      • CodeGenerator
          Render framework-specific GUI source files and asset templates.

    Result:
      A complete runnable GUI/plugin folder (PyQt6/PyMOL, Tkinter/VMD, or Panel/Web).
    """

    def __init__(
        self, 
        ui_file: str,
        exe_name: str,
        plugin_title: str,
        flags_file: str,
        post_script: str | None = None,
        update_flags_file: str = None,
        gui_format: str = "pyqt",
        output_folder: str = None,
        add_additional_options: bool = True,
        capture_env: bool = True,
        spec_file: str | None = None,
        feedback_url: str = "",
    ) -> None:
        """Initialize a new workflow manager."""
        self.add_additional_options = add_additional_options
        self.capture_env = capture_env
        # Existing formal specification (JSON): when given, the .ui file and the
        # executable help are not parsed again.
        self.spec_file = spec_file
        self.feedback_url = feedback_url or ""
        self.ui_file = ui_file
        self.exe_name = exe_name
        self.plugin_title = plugin_title
        self.flags_file = flags_file
        self.post_script = post_script or ""
        self.update_flags_file = update_flags_file
        self.gui_format = gui_format
        self.output_folder = output_folder

    def run(self) -> None:
        """
        Execute the complete workflow:

          1) Derive app name + JSON target filename.
          2) Convert `.ui` → base JSON widget/geometry specification.
          3) Parse CLI help + selected flags → inject GUI input panel.
          4) (Optional) Inject update-panel controls for dynamic refresh.
          5) Generate framework-specific GUI code files.
          6) Copy template assets and install generated code.
        
        Output:
          A fully materialized GUI project directory at `self.output_folder`.

        Notes:
          • Platform subfolder is chosen automatically unless explicitly given.
          • JSON file serves as an intermediate reproducible specification.
          • Output folder becomes:
                <base>/pymol, <base>/vmd, or <base>/web
        """
        app_name = self.plugin_title
        json_file = f"{app_name}_gui.json"
        if not self.output_folder:
            self.output_folder = f"./{app_name}_{self.gui_format}_gui"
        elif not (self.output_folder.endswith("vmd") or self.output_folder.endswith("pymol") or self.output_folder.endswith("web") or self.output_folder.endswith("chimerax")):
            if self.gui_format in {"pyqt", "qt", "pymol", "pymol-integrated"}:
                platform = "pymol"
            elif self.gui_format in {"chimerax", "chimerax-bundle"}:
                platform = "chimerax"
            elif self.gui_format in {"tkinter", "tk", "vmd"}:
                platform = "vmd"
            else:
                platform = "web"
            self.output_folder = f"{self.output_folder}/{platform}"
        
        if self.spec_file:
            json_file = self.spec_file
        else:
            self._ui2json(app_name, json_file)

        feedback_kw = {"feedback_url": self.feedback_url} if self.feedback_url else {}
        gui_codes = CodeGenerator.generate_codes(
            json_file,
            self.gui_format,
            self.exe_name,
            self.post_script,
            capture_env=self.capture_env,
            **feedback_kw,
        )

        self._build_gui_codes_folder(gui_codes)
        
        print(f"Generated GUI project folder: {self.output_folder}")
        if self.gui_format in {"chimerax", "chimerax-bundle"}:
            print(f"Install the ChimeraX bundle with: devel install {Path(self.output_folder).resolve()}, in the ChimeraX command line")
        else:
            print(f"Run qt / tk codes with: python gui.py, in {self.output_folder}")
            print(f"Run panel codes with: panel serve gui.py --show, in {self.output_folder}")

    def _ui2json(self, app_name: str, json_file: str) -> None:
        ui2json_converter = UiToJsonConverter(self.ui_file)
        json_content = ui2json_converter.convert()
        input_panel_generator = GUIInputPanelJsonGenerator(
            app_name, self.exe_name, json_content, self.flags_file, self.post_script, json_file,
            add_additional_options=self.add_additional_options,
        )
        input_panel_generator.generate()
        if self.update_flags_file:
            update_panel_generator = GUIUpdatePanelJsonGenerator(
                json_content, self.update_flags_file, json_file
            )
            update_panel_generator.generate()

    def _build_gui_codes_folder(self, gui_codes: Dict[str, str]) -> None:
        template_folder = self._set_default_template_folder()
        output_path = Path(self.output_folder)
        output_path.mkdir(parents=True, exist_ok=True)
        for item in template_folder.rglob("*"):
            relative_path = item.relative_to(template_folder)
            target_path = output_path / relative_path
            if item.is_dir():
                target_path.mkdir(parents=True, exist_ok=True)
            else:
                target_path.write_bytes(item.read_bytes())
                
        for filename, code in gui_codes.items():
            file_path = output_path / filename
            file_path.write_text(code, encoding="utf-8")
    
    def _set_default_template_folder(self) -> Path:
        if self.gui_format in {"pyqt", "qt", "pymol", "pymol-integrated"}:
            subdir = "pymol"
        elif self.gui_format in {"chimerax", "chimerax-bundle"}:
            subdir = "chimerax"
        elif self.gui_format in {"tkinter", "tk", "vmd"}:
            subdir = "vmd"
        elif self.gui_format in {"panel-ngljs", "web-ngljs"}:
            subdir = "web-ngljs"
        elif self.gui_format in {"panel-threejs", "web-threejs"}:
            subdir = "web-threejs"
        else:
            raise ValueError(f"Unsupported gui_format: {self.gui_format}")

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
            template_path = root / "Applications" / "AutoCLIP" / "template_files" / subdir
            if template_path.exists():
                return template_path
            attempted_paths.append(str(template_path))

        raise FileNotFoundError(
            "Default template folder not found. Looked in: " + ", ".join(attempted_paths)
        )
