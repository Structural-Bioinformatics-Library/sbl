"""
Schema definition, dataclasses, and parsing utilities for the SBL GUI JSON specification.

This module formalizes the JSON interface used to describe auto-generated GUI layouts.
It provides:

  • A JSON Schema that fully specifies the expected structure and allowed fields.
  • Python dataclasses that serve as a typed in-memory representation of the specification.
  • Validation utilities (JSON Schema–based) to ensure correctness and reproducibility.
  • Parsing helpers to construct typed Python objects from validated JSON dictionaries.

This machinery ensures that GUI definitions produced by the UI-to-Spec generator
remain portable, machine-verifiable, and version-stable across GUI backends
(PyQt6, Tkinter, Panel).

Typical usage:

    from gui_json_schema import ParseGUI

    # Validate on disk
    ParseGUI.validate_gui_spec("gui_spec.json")

    # Load and parse in memory
    import json
    with open("gui_spec.json") as f:
        data = json.load(f)
    gui = ParseGUI.parse_gui(data)
    print(gui.window.title)

The JSON schema enforced here is part of the end-to-end, reproducible GUI
generation pipeline supporting the SBL AutoCLIP ecosystem.
"""


from __future__ import annotations

import json
from dataclasses import dataclass, field
from typing import Any, Dict, List, Optional

import jsonschema
from jsonschema import validate


# JSON Schema describing the canonical GUI specification format.
#
# The schema enforces structural constraints on every generated UI:
#   • Required window fields (title, dimensions, children)
#   • Typed widget tree with layout and geometry metadata
#   • Metadata block that binds a GUI to a CLI executable + post-analysis logic
#
# This schema functions as:
#   1) A contract between the UI-to-JSON stage and the code-generation stage.
#   2) An interoperability layer across GUI frameworks.
#   3) A reproducibility and safety check — malformed specs fail fast.
#
# AdditionalProperties=False ensures strictness: no unexpected fields silently pass.
# This guards GUI generation against schema drift and editing artifacts.
gui_schema: Dict[str, Any] = {
    "type": "object",
    "properties": {
        "window": {
            "type": "object",
            "properties": {
                "title": {"type": "string"},
                "width": {"type": "integer"},
                "height": {"type": "integer"},
                "children": {
                    "type": "array",
                    "items": {"$ref": "#/definitions/widget"},
                },
            },
            "required": ["title", "width", "height", "children"],
            "additionalProperties": False,
        },
        "metadata": {
            "type": "object",
            "properties": {
                "exe_name": {"type": "string"},
                "post_script": {"type": "string"},
            },
            "required": ["exe_name", "post_script"],
            "additionalProperties": False,
        },
    },
    "required": ["window", "metadata"],
    "additionalProperties": False,
    "definitions": {
        "widget": {
            "type": "object",
            "properties": {
                "type": {"type": "string"},
                "label": {"type": "string"},
                "defaultvalue": {"type": ["string", "boolean"]},
                "widgetvariable": {"type": "string"},
                "action": {"type": "string"},
                "children": {
                    "type": "array",
                    "items": {"$ref": "#/definitions/widget"},
                },
                "layout": {"type": "string"},
                "style": {"type": "string"},
                "hint": {"type": "string"},
                "flag": {"type": "string"},
                "entry_type": {"type": "string"},
                "values": {"type": "array", "items": {"type": "string"}},
                "min": {"type": "number"},
                "max": {"type": "number"},
                "step": {"type": "number"},
                "file_path": {"type": "string"},
                "files_glob": {"type": "string"},
                "height": {"type": "integer"},
                "width": {"type": "integer"},
                "x": {"type": "integer"},
                "y": {"type": "integer"},
                "col_start": {"type": "integer"},
                "row_start": {"type": "integer"},
                "col_end": {"type": "integer"},
                "row_end": {"type": "integer"},
            },
            "required": ["type"],
            "additionalProperties": False,
        }
    },
}


@dataclass
class Widget:
    """
    Representation of a single GUI widget node in the hierarchical GUI tree.

    Fields correspond closely to the JSON schema and remain deliberately generic
    to support multiple backend frameworks (PyQt6, Tkinter, Panel).

    Semantics:
        type           : Widget category (e.g. "Label", "Button", "Entry").
        label          : Human-readable text displayed near the widget.
        defaultvalue   : Initial value shown before user modification.
        values         : Allowed values of a "Combobox" widget (drop-down list).
        min,max,step   : Bounds and increment of a "Spinbox" widget.
        widgetvariable : Internal variable name bound to the widget state.
        action         : Callback name (buttons / run triggers).
        children       : Nested child widgets (recursive tree structure).
        layout         : Layout hint (grid, row, column, absolute, panel grid).
        style          : Optional frontend styling hint (class, css tag, etc.).
        hint           : Tooltip or contextual help text.
        flag           : CLI flag mapped to this widget in the generated GUI.
        file_path      : Single file input path (if applicable).
        files_glob     : Pattern for multi-file selection / dynamic panels.
        height,width   : Pixel dimensions (absolute backends).
        x,y            : Absolute pixel coordinates (Qt / Tk absolute layout mode).
        col_start/...  : Grid coordinates for Panel-based layouts.

    Notes:
        • Unknown JSON fields are intentionally dropped upstream to maintain API stability.
        • This object is strictly an in-memory model — not a visual widget instance.
    """

    type: str
    label: Optional[str] = None
    defaultvalue: Optional[Any] = None
    widgetvariable: Optional[str] = None
    action: Optional[str] = None
    children: Optional[List["Widget"]] = field(default_factory=list)
    layout: Optional[str] = None
    style: Optional[str] = None
    hint: Optional[str] = None
    flag: Optional[str] = None
    entry_type: Optional[str] = None
    values: Optional[List[str]] = None
    min: Optional[float] = None
    max: Optional[float] = None
    step: Optional[float] = None
    file_path: Optional[str] = None
    files_glob: Optional[str] = None
    height: Optional[int] = None
    width: Optional[int] = None
    x: Optional[int] = None
    y: Optional[int] = None
    col_start: Optional[int] = None
    row_start: Optional[int] = None
    col_end: Optional[int] = None
    row_end: Optional[int] = None


@dataclass
class Window:
    """Top-level container for the GUI.

    Attributes:
        title: Window title text.
        width: Window width in pixels.
        height: Window height in pixels.
        children: The list of top-level child widgets contained by the window.
    """

    title: str
    width: int
    height: int
    children: List[Widget]


@dataclass
class Metadata:
    """
    Execution-time metadata describing how the GUI integrates with a CLI program.

    exe_name   : CLI executable invoked when the GUI launches computations.
    post_script: Optional Python post-analysis module for result visualization.

    This block provides the binding between a declarative GUI layout and its
    execution pipeline in the AutoCLIP workflow.
    """

    exe_name: str
    post_script: str


@dataclass
class GUI:
    """In-memory representation of a validated GUI specification.

    Attributes:
        window: The root window object.
        metadata: Auxiliary integration metadata.
    """

    window: Window
    metadata: Metadata


class ParseGUI:
    """
    Static parsing + validation helpers for GUI JSON specifications.

    Responsibilities:
      • Validate raw JSON against the formal schema.
      • Recursively construct typed dataclass instances (`Window`, `Widget`, `Metadata`).
      • Enforce strict filtering — only schema-declared fields are retained.

    This abstraction decouples JSON I/O from UI logic and ensures deterministic
    parsing independent of GUI backend framework choice.
    """

    @staticmethod
    def parse_widget(data: Dict[str, Any]) -> Widget:
        """
        Construct a `Widget` dataclass from a validated widget dictionary.

        Features:
          • Recursively parses `children` entries.
          • Filters out unknown keys (schema-driven strictness).
          • Maintains forward-compatibility if JSON contains UI editor noise.

        Returns a clean `Widget` tree suitable for layout engines and code-gen.
        """
        if "children" in data:
            data["children"] = [ParseGUI.parse_widget(w) for w in data["children"]]

        widget_fields = {field.name for field in Widget.__dataclass_fields__.values()}
        filtered_data = {k: v for k, v in data.items() if k in widget_fields}

        return Widget(**filtered_data)

    @staticmethod
    def parse_gui(data: Dict[str, Any]) -> GUI:
        """
        Validate and convert a top-level JSON spec into a `GUI` dataclass.

        Pipeline:
            1. JSON Schema validation (raises on violation).
            2. Recursive widget tree construction.
            3. Metadata extraction.
        
        Returns:
            Fully-typed `GUI` representation of the specification.
        """
        validate(instance=data, schema=gui_schema)

        window_data = data["window"]
        children = [ParseGUI.parse_widget(w) for w in window_data["children"]]
        window = Window(
            title=window_data["title"],
            width=window_data["width"],
            height=window_data["height"],
            children=children,
        )

        metadata = None
        if "metadata" in data:
            metadata_data = data["metadata"]
            metadata = Metadata(**metadata_data)

        return GUI(window=window, metadata=metadata)  # type: ignore[arg-type]

    @staticmethod
    def validate_gui_spec(spec_path: str) -> bool:
        """
        Validate a GUI JSON file against the schema on disk.

        Prints detailed human-readable error messages including JSON path context.
        Returns True on success, False on validation failure or IO error.

        Intended for CLI usage and pre-generation sanity checks.
        """
        try:
            with open(spec_path, "r", encoding="utf-8") as f:
                gui_data = json.load(f)

            validate(instance=gui_data, schema=gui_schema)
            print(f"GUI specification is valid: {spec_path}")
            return True

        except jsonschema.ValidationError as e:
            print(f"Validation error in {spec_path}:")
            print(f"   {e.message}")
            if e.absolute_path:
                print(f"   Path: {' -> '.join(str(p) for p in e.absolute_path)}")
            return False

        except Exception as e:
            print(f"Error validating {spec_path}: {e}")
            return False
