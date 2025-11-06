"""
Build structured GUI JSON specifications from Qt Designer `.ui` files and
command-line interface (CLI) descriptions.

This module implements the "UI-to-Spec" stage of the SBL GUI generation pipeline.
It translates visual widget layouts from Qt Designer and semantic CLI metadata
into a reproducible, framework-agnostic JSON specification.

Three primary utilities are provided:

* `UiToJsonConverter`
    Parse a Qt `.ui` XML file, extract window geometry and user-placed widgets,
    and normalize them into a JSON layout skeleton. Widget rectangles are mapped
    onto a discrete 5-px grid and converted into 1-based row/column spans with a
    deterministic overlap resolver. Meaningful widget names in the Qt file
    (e.g., `outputFigure1`) are mapped to semantic types (`ImageView`, `TableView`, etc.).

* `GUIInputPanelJsonGenerator`
    Parse a CLI tool's `--help` text (supports C/C++ help patterns and Python
    `argparse` output) along with a curated flag list. Inject an Input Panel into
    the JSON, including:
       — labeled entry fields and checkboxes
       — tooltips derived from help text
       — `Additional options` free-text field
       — a primary **Run** button
    Also populates metadata fields (`exe_name`, `post_script`) for downstream
    execution and post-analysis steps.

* `GUIUpdatePanelJsonGenerator`
    Read a CSV-like `update_area_flags.txt` configured as:
         ``flag, Label, Description``
    and append an Update Panel containing labeled entry rows plus an
    **Update Results** button. This panel supports incremental post-analysis
    runs without re-executing the full simulation or CLI job.

Workflow summary:

    # 1) Convert the Qt `.ui` to a baseline JSON widget geometry map.
    conv = UiToJsonConverter("layout.ui")
    base = conv.convert()

    # 2) Add CLI-derived input controls.
    gen = GUIInputPanelJsonGenerator(
        app_name="MyApp",
        exe="myapp",
        input_json=base,
        flags_file="flags.txt",
        post_script="post.py",
        output_json_path="with_input.json",
    )
    gen.generate()

    # 3) Optionally attach an Update Panel for post-analysis requests.
    up = GUIUpdatePanelJsonGenerator(
        input_json=base,
        update_flags_file="update_area_flags.txt",
        output_json_path="final_layout.json",
    )
    up.generate()

This module therefore bridges visual design and execution semantics,
producing a single structured specification consumable by the code-generation
stage for PyQt6/PyMOL, Tkinter/VMD, or Panel-based web GUIs.
"""


from __future__ import annotations

import re
import xml.etree.ElementTree as ET
from typing import Dict, List, Optional, Tuple

from gui_ui2json_grid_assigner import _GridAssigner


##\sbl_add_package_main_class{Plugin_manager, SBL::gui_ui2json::UItoJsonConverter ,
##                            Converter for Qt Designer `.ui` files to a structured JSON layout.,
##                            Extracts widget geometry and metadata from the `.ui` file.
##                       }
class UiToJsonConverter:
    """Converter for Qt Designer `.ui` files to a structured JSON layout.

    The converter extracts the main window geometry and flattens descendant
    widget rectangles into a simple list of components, mapping certain well‐
    known name patterns to semantic widget types (e.g., `outputText1` -> TextArea).

    Attributes:
        ui_path: Filesystem path to the `.ui` XML file.
        tree: Parsed ElementTree of the input file.
        root: Root element of the parsed XML.
    """

    def __init__(self, ui_path: str):
        """Initialize the converter with a path to a `.ui` file.

        Args:
            ui_path: Path to the input `.ui` XML file.

        Raises:
            ET.ParseError: If the XML cannot be parsed.
            FileNotFoundError: If `ui_path` does not exist.
        """
        self.ui_path = ui_path
        self.tree = ET.parse(ui_path)
        self.root = self.tree.getroot()

    def convert(self) -> Dict:
        """Convert the `.ui` file into a JSON-compatible dictionary.

        This extracts the top-level window geometry, enumerates widgets into a
        flat list, and assigns `col`/`row` indices based on absolute positions.

        Returns:
            A dictionary with a single `"window"` key that contains `title`,
            `width`, `height`, and `children` (list of widgets).
        """
        window_data = self.extract_window_geometry()
        window_data["children"] = self.parse_widgets()
        _GridAssigner.assign_columns_and_rows(window_data["children"])
        return {"window": window_data}

    def extract_window_geometry(self) -> Dict[str, int]:
        """Extract the main window's size and a default title.

        Returns:
            A dictionary with `title`, `width`, and `height` keys. If the
            geometry is not found, falls back to an 800x600 template.
        """
        main_widget = self.root.find(".//widget[@name='Form']")
        if main_widget is not None:
            geom = self.extract_geometry_from(main_widget)
            if geom:
                return {
                    "title": "SBL GUI Template",
                    "width": geom["width"],
                    "height": geom["height"],
                }
        return {"title": "SBL GUI Template", "width": 800, "height": 600}

    def parse_widgets(self) -> List[Dict]:
        """Parse descendant widgets and convert them to layout entries.

        The method scans all `.//widget` elements and uses `determine_type_and_meta`
        to map widget names to logical types (e.g., `ImageView`, `TableView`).
        For each recognized widget, it extracts geometry and returns a flat list.

        Returns:
            A list of dictionaries with at least `type`, `x`, `y`, `width`, `height`.
            Additional metadata (e.g., `file_path`, `label`) is included when known.
        """
        layout: List[Dict] = []
        for widget in self.root.findall(".//widget"):
            name = widget.get("name", "")
            widget_type, meta = self.determine_type_and_meta(name)
            if widget_type:
                geometry = self.extract_geometry_from(widget)
                if geometry:
                    layout.append({"type": widget_type, **(meta or {}), **geometry})
                else:
                    print(f"Warning: No geometry found for widget '{name}'")
        return layout

    @staticmethod
    def extract_geometry_from(widget: ET.Element) -> Optional[Dict[str, int]]:
        """Extract `x`, `y`, `width`, and `height` from a widget element.

        Args:
            widget: XML element representing a widget with a `geometry` property.

        Returns:
            A dictionary with integer geometry if present, otherwise `None`.
        """
        rect = widget.find("property[@name='geometry']/rect")
        if rect is None:
            return None
        return {
            "x": int(rect.findtext("x", "0")),
            "y": int(rect.findtext("y", "0")),
            "width": int(rect.findtext("width", "100")),
            "height": int(rect.findtext("height", "30")),
        }

    @staticmethod
    def determine_type_and_meta(
        name: str,
    ) -> Tuple[Optional[str], Optional[Dict[str, str]]]:
        """Infer widget type and metadata from its Qt object `name`.

        Naming conventions supported:

        * `inputPanel` -> `"Frame"` with label `"Input Panel"`.
        * `outputText<N>` -> `"TextArea"` with `file_path="outputText<N>.txt"`.
        * `outputFigure<N>` -> `"ImageView"` with `file_path="outputFigure<N>.png"`.
        * `outputPDF<N>` -> `"ImageView"` with `file_path="outputPDF<N>.pdf"`.
        * `outputTable<N>` -> `"TableView"` with `file_path="outputTable<N>.csv"`.
        * `outputHtml<N>` or `outputHTML<N>` -> `"HtmlView"` with `file_path="outputHtml<N>.html"`.
        * `outputHtmlTabs` -> `"HtmlView"` with `files_glob="outputHtml*.html"` (render multiple HTML files as tabs).

        Args:
            name: The Qt object name string.

        Returns:
            A `(type, meta)` tuple where `type` is a string such as `"TextArea"`
            and `meta` is a small dictionary of extra fields, or `(None, None)`
            when the name pattern is not recognized.
        """
        if name == "inputPanel":
            return "Frame", {"label": "Input Panel"}
        elif name == "updatePanel":
            return "Frame", {"label": "Update Panel"}
        elif re.match(r"outputText\d*", name):
            return "TextArea", {"file_path": name + ".txt"}
        elif re.match(r"outputFigure\d*", name):
            return "ImageView", {"file_path": name + ".png"}
        elif re.match(r"outputPDF\d*", name):
            return "ImageView", {"file_path": name + ".pdf"}
        elif re.match(r"outputTable\d*", name):
            return "TableView", {"file_path": name + ".csv"}
        elif name in ("outputHtmlTabs", "outputHTMLTabs"):
            return "HtmlView", {"files_glob": "outputHtml*.html"}
        elif re.match(r"(outputHtml|outputHTML)\d*", name):
            base = re.sub(r"^outputHTML", "outputHtml", name)
            return "HtmlView", {"file_path": base + ".html"}
        return None, None
