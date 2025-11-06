import json
import pytest
from pathlib import Path
import sys
import os

# Ensure the package root (Applications/Plugin_manager/python) is on sys.path
THIS_DIR = os.path.dirname(__file__)
PKG_ROOT = os.path.abspath(os.path.join(THIS_DIR, os.pardir))
if PKG_ROOT not in sys.path:
    sys.path.insert(0, PKG_ROOT)

from SBL.gui_json_schema import ParseGUI, gui_schema, Widget, Window, Metadata, GUI
import jsonschema


def test_parse_valid_gui_spec():
    spec = {
        "window": {
            "title": "Test Window",
            "width": 800,
            "height": 600,
            "children": [
                {"type": "Label", "label": "Hello"},
                {"type": "Button", "action": "run_task"},
            ],
        },
        "metadata": {
            "exe_name": "dummy.exe",
            "post_script": "post_process.py",
        },
    }

    gui = ParseGUI.parse_gui(spec)

    assert isinstance(gui, GUI)
    assert isinstance(gui.window, Window)
    assert isinstance(gui.metadata, Metadata)

    assert gui.window.title == "Test Window"
    assert gui.window.width == 800
    assert gui.window.height == 600
    assert len(gui.window.children) == 2
    assert all(isinstance(w, Widget) for w in gui.window.children)
    
    
def test_nested_widgets_parsed():
    spec = {
        "window": {
            "title": "Nested Test",
            "width": 400,
            "height": 300,
            "children": [
                {
                    "type": "Panel",
                    "children": [
                        {"type": "Label", "label": "Nested Label"},
                        {"type": "Entry", "widgetvariable": "input1"},
                    ],
                }
            ],
        },
        "metadata": {"exe_name": "tool", "post_script": "post.py"},
    }

    gui = ParseGUI.parse_gui(spec)

    parent = gui.window.children[0]
    assert parent.type == "Panel"
    assert len(parent.children) == 2
    assert parent.children[0].type == "Label"
    assert parent.children[1].type == "Entry"

def test_unknown_widget_fields_filtered():
    spec = {
        "window": {
            "title": "Filtering Test",
            "width": 100,
            "height": 100,
            "children": [
                {
                    "type": "Button",
                    "label": "Run",
                    "unknown_field": "SHOULD_BE_REMOVED",
                }
            ],
        },
        "metadata": {"exe_name": "cmd", "post_script": "post.py"},
    }

    # Test that unknown fields cause validation to fail
    with pytest.raises(jsonschema.exceptions.ValidationError, match="Additional properties are not allowed"):
        gui = ParseGUI.parse_gui(spec)
    
def test_schema_missing_required_field():
    invalid_spec = {
        "window": {  # missing width, height, children
            "title": "Oops"
        },
        "metadata": {"exe_name": "a", "post_script": "b"},
    }

    with pytest.raises(jsonschema.ValidationError):
        ParseGUI.parse_gui(invalid_spec)

def test_schema_rejects_extra_top_level_property():
    bad_spec = {
        "window": {
            "title": "X",
            "width": 100,
            "height": 100,
            "children": [],
        },
        "metadata": {"exe_name": "a", "post_script": "b"},
        "extra": "NOPE",
    }

    with pytest.raises(jsonschema.ValidationError):
        ParseGUI.parse_gui(bad_spec)

def test_validate_gui_spec_success(tmp_path: Path):
    file = tmp_path / "valid.json"
    file.write_text(json.dumps({
        "window": {"title": "X", "width": 1, "height": 1, "children": []},
        "metadata": {"exe_name": "x", "post_script": "y"},
    }))

    assert ParseGUI.validate_gui_spec(str(file)) is True

def test_validate_gui_spec_failure(tmp_path: Path):
    file = tmp_path / "invalid.json"
    file.write_text(json.dumps({"window": {"title": "Missing metadata"}}))

    assert ParseGUI.validate_gui_spec(str(file)) is False
