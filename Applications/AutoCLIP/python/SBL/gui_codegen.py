"""
Framework-agnostic dispatcher for generating runnable GUI source code from a
declarative JSON GUI specification.

This module provides a unified entry point (:class:`CodeGenerator`) that consumes
a validated GUI JSON file (see `gui_json_schema`) and routes generation to the
appropriate backend code emitter. It is part of the SBL UI generation pipeline,
sitting after the `.ui → JSON specification` phase and before project folder
materialization.

Supported output targets:

- **PyQt6 / PyMOL desktop plugin** (standalone)
- **PyMOL-integrated plugin** (uses pymol.Qt, registered in PyMOL menu)
- **Tkinter / VMD desktop plugin**
- **Panel web app** (NGL.js or Three.js visualization)

Core responsibilities:

- Parse the JSON specification into an in-memory `GUI` object
- Select the correct backend generator based on the requested framework
- Invoke the backend generator to produce a complete Python GUI source file
- Remain stateless — file generation and project scaffolding occur upstream

Key design notes:

- Parsing uses :func:`gui_json_schema.ParseGUI.parse_gui`
- Backends are imported lazily to avoid unnecessary dependencies
- No filesystem writes are performed here; caller decides where to persist output
- Supported aliases provide ergonomic symmetry with CLI usage
    - "qt" → PyQt, "tk" → Tkinter, "pymol"/"vmd" for plugin conventions
    - "pymol-integrated" for PyMOL plugins using pymol.Qt bindings
    - "panel-ngljs" and "panel-threejs" for web visualization backends

Example:

    from gui_codegen import CodeGenerator

    src = CodeGenerator.generate_codes(
        spec_file="spec.json",
        framework="panel-ngljs",
        exe_name="my_tool",
        post_script="post_analysis.py",
    )
    # User persists source if desired:
    # Path("gui.py").write_text(src, encoding="utf-8")

Raises:
    ValueError:
        If an unsupported framework is requested.

This module is intentionally minimal — the heavy lifting (layout rendering,
widget binding, Panel object graph construction, etc.) is delegated to
backend-specific generators in `gui_codegen_*.py`.
"""

from __future__ import annotations

import json

from gui_json_schema import ParseGUI


##\sbl_add_package_main_class{AutoCLIP, SBL::gui_codegen::CodeGenerator ,
##                            Converts a JSON GUI specification into runnable source code for a selected GUI framework.,
##                            Serves as the main entry point for the GUI code generation process\, handling the orchestration of various steps involved in transforming a JSON specification into a fully functional GUI application.
##                       }
class CodeGenerator:
    """
    Stateless dispatch class that converts a JSON GUI specification into
    runnable source code for a selected GUI framework.

    Pipeline stage:
        Spec JSON → Parsed `GUI` object → Framework-specific Python code

    Backends:
        * PyQt6 (`gui_codegen_PyQt6.GeneratorPyQt6`)
        * Tkinter (`gui_codegen_Tkinter.GeneratorTkinter`)
        * Panel (`gui_codegen_panel.GeneratorPanel`, NGL.js or Three.js mode)

    Characteristics:
        - No internal state retained
        - Lazy imports to keep dependency footprint minimal
        - Caller decides where to store the produced code file(s)

    Typical usage:

        from gui_codegen import CodeGenerator

        python_source = CodeGenerator.generate_codes(
            spec_file="Spec.json",
            framework="pyqt",
            exe_name="analyze.exe",
            post_script="post.py",
        )
    """

    @staticmethod
    def cli_flags(gui_object) -> dict:
        """Map each widget variable bound to a CLI flag to the flag as written in the help.

        The generated command services rebuild a flag from the variable name
        (``--`` + name) only when it is not in this map, so single-dash flags such
        as ``-in`` or ``-no_area`` are passed unchanged. Each backend names the
        variable of a checkbox differently: all the names are recorded.
        """
        from gui_codegen_utils import sanitize_name

        flags: dict = {}

        def walk(widgets):
            for w in widgets or []:
                flag = getattr(w, "flag", None)
                if flag:
                    keys = {flag.lstrip("-").replace("-", "_")}
                    if w.widgetvariable:
                        keys.add(w.widgetvariable)
                    keys.add(sanitize_name(w.widgetvariable or w.label or ""))
                    for key in keys:
                        flags.setdefault(key, flag)
                walk(getattr(w, "children", None))

        walk(gui_object.window.children)
        return flags

    @staticmethod
    def output_dirs(gui_object) -> list:
        """Widget variables of the options marked ``isOutputDir`` in the specification."""
        keys: set = set()

        def walk(widgets):
            for w in widgets or []:
                if getattr(w, "flag", None) and getattr(w, "entry_type", None) == "isOutputDir" and w.widgetvariable:
                    keys.add(w.widgetvariable)
                walk(getattr(w, "children", None))

        walk(gui_object.window.children)
        return sorted(keys)

    @staticmethod
    def _add_cli_flags(codes: dict, gui_object) -> dict:
        """Add ``cli_flags.json`` and ``output_dirs.json`` to ``mvp/services`` next to ``mvp/config.py``."""
        config = next((k for k in codes if k.endswith("mvp/config.py")), None)
        if config is not None:
            services = config[: -len("config.py")] + "services/"
            codes[services + "cli_flags.json"] = json.dumps(CodeGenerator.cli_flags(gui_object), indent=2, sort_keys=True) + "\n"
            codes[services + "output_dirs.json"] = json.dumps(CodeGenerator.output_dirs(gui_object), indent=2) + "\n"
        return codes

    # Unified entry point
    @staticmethod
    def generate_codes(
        spec_file: str,
        framework: str,
        exe_name: str,
        post_script: str = "",
        capture_env: bool = True,
        feedback_url: str = "",
    ) -> str:
        """
        Generate Python GUI source code from a validated JSON specification.

        Args:
            spec_file: Path to the GUI spec file (UTF-8 encoded JSON).
            framework: Target UI backend; case-insensitive aliases allowed:
                ┌──────────────────────┬────────────────────┐
                │ Alias                │ Framework          │
                ├──────────────────────┼────────────────────┤
                │ "qt", "pyqt", "pymol"│ PyQt6              │
                │ "pymol-integrated"   │ PyMOL plugin       │
                │ "tk", "tkinter","vmd"│ Tkinter            │
                │ "panel-ngljs"        │ Panel + NGL.js     │
                │ "panel-threejs"      │ Panel + Three.js   │
                └──────────────────────┴────────────────────┘
            exe_name: Name of the CLI executable bound to the "Run" action.
            post_script: Optional Python script executed after CLI completion.

        Returns:
            String containing a fully-formed Python GUI module.
            Caller is responsible for writing it to disk if desired.

        Raises:
            ValueError: If the framework identifier is unknown.

        Workflow:
            1. Load JSON → dict
            2. Validate & parse → `GUI` dataclass tree
            3. Select backend generator and emit Python code
        """
        with open(spec_file, "r", encoding="utf-8") as f:
            gui_data = json.load(f)

        gui_object = ParseGUI.parse_gui(gui_data)
        fw = framework.lower()
        feedback_kw = {"feedback_url": feedback_url} if feedback_url else {}
        if fw in {"qt", "pyqt", "pymol"}:
            from gui_codegen_PyQt6 import GeneratorPyQt6

            generator = GeneratorPyQt6(gui_object, exe_name, post_script, **feedback_kw)
            return CodeGenerator._add_cli_flags(generator.generate_codes(), gui_object)
        if fw in {"pymol-integrated"}:
            from gui_codegen_pymol import GeneratorPyMOL

            generator = GeneratorPyMOL(gui_object, exe_name, post_script, **feedback_kw)
            return CodeGenerator._add_cli_flags(generator.generate_codes(), gui_object)
        if fw in {"chimerax", "chimerax-bundle"}:
            from gui_codegen_chimerax import GeneratorChimeraX

            # capture_env=False: do not record the local SBL environment (shareable plugins)
            generator = GeneratorChimeraX(
                gui_object, exe_name, post_script, env=None if capture_env else {}, **feedback_kw
            )
            return CodeGenerator._add_cli_flags(generator.generate_codes(), gui_object)
        if fw in {"tk", "tkinter", "vmd"}:
            from gui_codegen_Tkinter import GeneratorTkinter

            generator = GeneratorTkinter(gui_object, exe_name, post_script, **feedback_kw)
            return CodeGenerator._add_cli_flags(generator.generate_codes(), gui_object)
        if fw in {"panel-ngljs", "web-ngljs"}:
            from gui_codegen_panel import GeneratorPanel

            generator = GeneratorPanel(gui_object, exe_name, post_script, viewer_type="ngljs", **feedback_kw)
            return CodeGenerator._add_cli_flags(generator.generate_codes(), gui_object)
        if fw in {"panel-threejs", "web-threejs"}:
            from gui_codegen_panel import GeneratorPanel

            generator = GeneratorPanel(gui_object, exe_name, post_script, viewer_type="threejs", **feedback_kw)
            return CodeGenerator._add_cli_flags(generator.generate_codes(), gui_object)
        raise ValueError(
            f"Unsupported framework: '{framework}'. Supported: 'qt', 'pyqt', 'pymol', 'pymol-integrated', 'chimerax', 'tk', 'tkinter', 'vmd', 'panel', 'web'."
        )
