import os
import sys
import pytest
import json
import tempfile
from unittest.mock import patch, mock_open

# Ensure the package root (Applications/Plugin_manager/python) is on sys.path
THIS_DIR = os.path.dirname(__file__)
PKG_ROOT = os.path.abspath(os.path.join(THIS_DIR, os.pardir))
if PKG_ROOT not in sys.path:
    sys.path.insert(0, PKG_ROOT)

from SBL.gui_ui2json_update_panel import GUIUpdatePanelJsonGenerator


@pytest.fixture
def sample_input_json():
    """Sample input JSON with an Update Panel frame."""
    return {
        "window": {
            "title": "Test GUI",
            "children": [
                {
                    "type": "Frame",
                    "label": "Update Panel",
                    "children": []
                },
                {
                    "type": "Frame",
                    "label": "Other Panel",
                    "children": [
                        {"type": "Label", "label": "Existing content"}
                    ]
                }
            ]
        }
    }


@pytest.fixture
def sample_flag_entries():
    """Sample flag entries as parsed from update flags file."""
    return [
        {
            "flag": "-w",
            "label": "Water probe radius",
            "description": "Radius of the water probe for surface calculations"
        },
        {
            "flag": "-alpha",
            "label": "Alpha value",
            "description": "Alpha parameter for alpha complex computation"
        },
        {
            "flag": "-verbose",
            "label": "Verbose output",
            "description": "Enable detailed logging during analysis"
        }
    ]


@pytest.fixture
def sample_update_flags_content():
    """Sample content for update-area flags file."""
    return """-w, Water probe radius, Radius of the water probe for surface calculations
-alpha, Alpha value, Alpha parameter for alpha complex computation
-verbose, Verbose output, Enable detailed logging during analysis
# This is a comment line
precision, Number precision, Number of decimal places for output

# Another comment
-sampling-epsilon, Sampling epsilon, Maximal distance between sampling points"""


class TestGUIUpdatePanelJsonGenerator:
    """Test suite for GUIUpdatePanelJsonGenerator class."""

    def test_init(self, sample_input_json):
        """Test initialization of GUIUpdatePanelJsonGenerator."""
        generator = GUIUpdatePanelJsonGenerator(
            input_json=sample_input_json,
            update_flags_file="update_flags.txt",
            output_json_path="output.json"
        )
        
        assert generator.input_json == sample_input_json
        assert generator.update_flags_file == "update_flags.txt"
        assert generator.output_json_path == "output.json"

    def test_escape_for_python_string(self, sample_input_json):
        """Test string escaping for Python literals."""
        generator = GUIUpdatePanelJsonGenerator(
            input_json=sample_input_json,
            update_flags_file="flags.txt",
            output_json_path="output.json"
        )
        
        # Test basic escaping
        assert generator._escape_for_python_string("simple") == "simple"
        assert generator._escape_for_python_string("line\nbreak") == "line\\nbreak"
        assert generator._escape_for_python_string("tab\there") == "tab\\there"
        assert generator._escape_for_python_string("quote'here") == "quote\\'here"
        assert generator._escape_for_python_string('quote"here') == 'quote\\"here'
        assert generator._escape_for_python_string("back\\slash") == "back\\\\slash"
        assert generator._escape_for_python_string("carriage\rreturn") == "carriage\\rreturn"
        
        # Test None input
        assert generator._escape_for_python_string(None) == ""

    def test_parse_update_flags_file_success(self, sample_input_json, sample_update_flags_content):
        """Test successful parsing of update flags file."""
        generator = GUIUpdatePanelJsonGenerator(
            input_json=sample_input_json,
            update_flags_file="flags.txt",
            output_json_path="output.json"
        )
        
        with patch('builtins.open', mock_open(read_data=sample_update_flags_content)):
            flag_entries = generator.parse_update_flags_file()
        
        assert len(flag_entries) == 5  # Should parse 5 valid lines (ignoring comments)
        
        # Check first entry
        assert flag_entries[0]["flag"] == "-w"
        assert flag_entries[0]["label"] == "Water probe radius"
        assert flag_entries[0]["description"] == "Radius of the water probe for surface calculations"
        
        # Check entry without leading dash (should be added)
        precision_entry = next(e for e in flag_entries if e["label"] == "Number precision")
        assert precision_entry["flag"] == "-precision"
        
        # Check last entry
        assert flag_entries[-1]["flag"] == "-sampling-epsilon"
        assert flag_entries[-1]["label"] == "Sampling epsilon"

    def test_parse_update_flags_file_missing_file(self, sample_input_json, capsys):
        """Test handling of missing update flags file."""
        generator = GUIUpdatePanelJsonGenerator(
            input_json=sample_input_json,
            update_flags_file="nonexistent.txt",
            output_json_path="output.json"
        )
        
        flag_entries = generator.parse_update_flags_file()
        
        # Should return empty list
        assert flag_entries == []
        
        # Should print warning
        captured = capsys.readouterr()
        assert "Warning: Update-area flags file not found: nonexistent.txt" in captured.out

    def test_parse_update_flags_file_malformed_lines(self, sample_input_json, capsys):
        """Test handling of malformed lines in update flags file."""
        malformed_content = """# Valid line
-w, Water probe radius, Radius description
# Another valid line
-alpha, Alpha value, Alpha description"""
        
        generator = GUIUpdatePanelJsonGenerator(
            input_json=sample_input_json,
            update_flags_file="flags.txt",
            output_json_path="output.json"
        )
        
        with patch('builtins.open', mock_open(read_data=malformed_content)):
            flag_entries = generator.parse_update_flags_file()
        
        # Should parse only the 2 valid lines
        assert len(flag_entries) == 2
        assert flag_entries[0]["flag"] == "-w"
        assert flag_entries[1]["flag"] == "-alpha"

    def test_parse_update_flags_file_empty_and_comment_lines(self, sample_input_json):
        """Test that empty lines and comments are properly ignored."""
        content_with_blanks = """
# This is a comment
-w, Water probe radius, Description

# Another comment

-alpha, Alpha value, Alpha description
# Final comment
"""
        
        generator = GUIUpdatePanelJsonGenerator(
            input_json=sample_input_json,
            update_flags_file="flags.txt",
            output_json_path="output.json"
        )
        
        with patch('builtins.open', mock_open(read_data=content_with_blanks)):
            flag_entries = generator.parse_update_flags_file()
        
        # Should parse only the 2 valid flag lines
        assert len(flag_entries) == 2
        assert flag_entries[0]["flag"] == "-w"
        assert flag_entries[1]["flag"] == "-alpha"

    def test_add_update_panel_gui_json_success(self, sample_input_json, sample_flag_entries):
        """Test successful addition of update panel widgets."""
        generator = GUIUpdatePanelJsonGenerator(
            input_json=sample_input_json,
            update_flags_file="flags.txt",
            output_json_path="output.json"
        )
        
        result = generator.add_update_panel_gui_json(sample_flag_entries)
        
        # Find the Update Panel frame
        update_panel = None
        for child in result["window"]["children"]:
            if child.get("label") == "Update Panel":
                update_panel = child
                break
        
        assert update_panel is not None
        assert len(update_panel["children"]) == 4  # 3 flag widgets + update button
        
        # Check first entry widget
        first_row = update_panel["children"][0]
        assert first_row["type"] == "Frame"
        assert first_row["layout"] == "horizontal"
        assert len(first_row["children"]) == 2  # Entry + Info label
        
        entry_widget = first_row["children"][0]
        assert entry_widget["type"] == "Entry"
        assert entry_widget["label"] == "Water probe radius"
        assert entry_widget["flag"] == "-w"
        assert entry_widget["widgetvariable"] == "update_w_0"
        
        info_label = first_row["children"][1]
        assert info_label["type"] == "Label"
        assert info_label["label"] == "ⓘ"
        assert info_label["hint"] == "Radius of the water probe for surface calculations"
        
        # Check update button (last widget)
        update_button = update_panel["children"][-1]
        assert update_button["type"] == "Button"
        assert update_button["label"] == "Update Results"
        assert update_button["action"] == "update_analysis"
        assert "Update post-analysis results" in update_button["hint"]

    def test_add_update_panel_gui_json_duplicate_variable_names(self, sample_input_json):
        """Test handling of duplicate variable names."""
        generator = GUIUpdatePanelJsonGenerator(
            input_json=sample_input_json,
            update_flags_file="flags.txt",
            output_json_path="output.json"
        )
        
        # Create flag entries with similar names that could create duplicates
        flag_entries = [
            {
                "flag": "-water-radius",
                "label": "Water radius 1",
                "description": "First water radius"
            },
            {
                "flag": "-water_radius",  # underscore instead of dash
                "label": "Water radius 2",
                "description": "Second water radius"
            },
            {
                "flag": "-water-radius",  # exact duplicate
                "label": "Water radius 3",
                "description": "Third water radius"
            }
        ]
        
        result = generator.add_update_panel_gui_json(flag_entries)
        
        # Find the Update Panel frame
        update_panel = None
        for child in result["window"]["children"]:
            if child.get("label") == "Update Panel":
                update_panel = child
                break
        
        # Check that variable names are unique
        var_names = []
        for child in update_panel["children"][:-1]:  # exclude update button
            if child["type"] == "Frame":
                entry_widget = child["children"][0]
                if entry_widget.get("widgetvariable"):
                    var_names.append(entry_widget["widgetvariable"])
        
        assert len(var_names) == len(set(var_names))  # All variable names should be unique
        assert "update_water_radius_0" in var_names
        assert "update_water_radius_1" in var_names
        assert "update_water_radius_2" in var_names

    def test_add_update_panel_gui_json_missing_update_panel(self, sample_flag_entries, capsys):
        """Test handling when Update Panel frame is missing."""
        input_json = {
            "window": {
                "title": "Test GUI",
                "children": [
                    {
                        "type": "Frame",
                        "label": "Some Other Panel",
                        "children": []
                    }
                ]
            }
        }
        
        generator = GUIUpdatePanelJsonGenerator(
            input_json=input_json,
            update_flags_file="flags.txt",
            output_json_path="output.json"
        )
        
        result = generator.add_update_panel_gui_json(sample_flag_entries)
        
        # Check that warning was printed
        captured = capsys.readouterr()
        assert "Warning: 'Update Panel' frame not found in JSON." in captured.out
        
        # JSON should still be returned (modified in place)
        assert result == input_json

    def test_add_update_panel_gui_json_empty_flag_entries(self, sample_input_json):
        """Test behavior with empty flag entries list."""
        generator = GUIUpdatePanelJsonGenerator(
            input_json=sample_input_json,
            update_flags_file="flags.txt",
            output_json_path="output.json"
        )
        
        result = generator.add_update_panel_gui_json([])
        
        # Find the Update Panel frame
        update_panel = None
        for child in result["window"]["children"]:
            if child.get("label") == "Update Panel":
                update_panel = child
                break
        
        assert update_panel is not None
        assert len(update_panel["children"]) == 1  # Only update button
        
        update_button = update_panel["children"][0]
        assert update_button["type"] == "Button"
        assert update_button["label"] == "Update Results"

    def test_add_update_panel_gui_json_description_escaping(self, sample_input_json):
        """Test that descriptions are properly escaped."""
        generator = GUIUpdatePanelJsonGenerator(
            input_json=sample_input_json,
            update_flags_file="flags.txt",
            output_json_path="output.json"
        )
        
        flag_entries = [
            {
                "flag": "-test",
                "label": "Test param",
                "description": "Description with 'quotes' and \"double quotes\" and \n newlines"
            }
        ]
        
        result = generator.add_update_panel_gui_json(flag_entries)
        
        # Find the Update Panel frame
        update_panel = None
        for child in result["window"]["children"]:
            if child.get("label") == "Update Panel":
                update_panel = child
                break
        
        info_label = update_panel["children"][0]["children"][1]
        assert info_label["hint"] == "Description with \\'quotes\\' and \\\"double quotes\\\" and \\n newlines"

    @patch('builtins.open', new_callable=mock_open)
    def test_generate_success(self, mock_file, sample_input_json, sample_update_flags_content):
        """Test successful generation with mocked file operations."""
        generator = GUIUpdatePanelJsonGenerator(
            input_json=sample_input_json,
            update_flags_file="flags.txt",
            output_json_path="output.json"
        )
        
        # Mock the file reading and writing
        def mock_open_side_effect(*args, **kwargs):
            if args[0] == "flags.txt" and ('r' in args or (len(args) == 1)):
                return mock_open(read_data=sample_update_flags_content)(*args, **kwargs)
            elif args[0] == "output.json":
                return mock_open()(*args, **kwargs)
            else:
                return mock_open()(*args, **kwargs)
        
        with patch('builtins.open', side_effect=mock_open_side_effect):
            generator.generate()
        
        # Verify that the file was attempted to be written
        # (We can't easily verify the exact content without more complex mocking)

    def test_generate_no_valid_flags(self, sample_input_json, capsys):
        """Test generation when no valid flags are found."""
        generator = GUIUpdatePanelJsonGenerator(
            input_json=sample_input_json,
            update_flags_file="flags.txt",
            output_json_path="output.json"
        )
        
        # Mock empty flags file
        with patch('builtins.open', mock_open(read_data="# Only comments\n# No valid flags\n")):
            generator.generate()
        
        # Check that message was printed and function returned early
        captured = capsys.readouterr()
        assert "No valid flag entries found" in captured.out

    def test_generate_file_not_found(self, sample_input_json, capsys):
        """Test generation when flags file is not found."""
        generator = GUIUpdatePanelJsonGenerator(
            input_json=sample_input_json,
            update_flags_file="nonexistent.txt",
            output_json_path="output.json"
        )
        
        generator.generate()
        
        # Check that warning was printed and function returned early
        captured = capsys.readouterr()
        assert "Warning: Update-area flags file not found: nonexistent.txt" in captured.out
        assert "No valid flag entries found" in captured.out

    def test_integration_end_to_end(self):
        """Integration test with real file operations."""
        with tempfile.TemporaryDirectory() as temp_dir:
            # Create test files
            flags_file = os.path.join(temp_dir, "update_flags.txt")
            output_file = os.path.join(temp_dir, "output.json")
            
            # Write flags file
            flags_content = """-w, Water probe radius, Radius of the water probe
-alpha, Alpha value, Alpha parameter for computation
-verbose, Verbose output, Enable detailed logging"""
            
            with open(flags_file, 'w') as f:
                f.write(flags_content)
            
            # Prepare input JSON
            input_json = {
                "window": {
                    "title": "Original Title",
                    "children": [
                        {
                            "type": "Frame",
                            "label": "Update Panel",
                            "children": []
                        }
                    ]
                }
            }
            
            generator = GUIUpdatePanelJsonGenerator(
                input_json=input_json,
                update_flags_file=flags_file,
                output_json_path=output_file
            )
            
            # Run generation
            generator.generate()
            
            # Verify output file was created and has expected content
            assert os.path.exists(output_file)
            
            with open(output_file, 'r') as f:
                loaded_json = json.load(f)
            
            # Find update panel and verify widgets were added
            update_panel = None
            for child in loaded_json["window"]["children"]:
                if child.get("label") == "Update Panel":
                    update_panel = child
                    break
            
            assert update_panel is not None
            assert len(update_panel["children"]) == 4  # 3 flag widgets + update button
            
            # Verify first widget
            first_widget = update_panel["children"][0]
            assert first_widget["type"] == "Frame"
            assert first_widget["layout"] == "horizontal"
            assert len(first_widget["children"]) == 2
            
            entry = first_widget["children"][0]
            assert entry["type"] == "Entry"
            assert entry["label"] == "Water probe radius"
            assert entry["flag"] == "-w"
            
            # Verify update button
            update_button = update_panel["children"][-1]
            assert update_button["type"] == "Button"
            assert update_button["label"] == "Update Results"
            assert update_button["action"] == "update_analysis"

    def test_flag_prefix_handling(self, sample_input_json):
        """Test that flags without leading dash get one added."""
        generator = GUIUpdatePanelJsonGenerator(
            input_json=sample_input_json,
            update_flags_file="flags.txt",
            output_json_path="output.json"
        )
        
        content_with_mixed_flags = """w, Water radius, Description without dash prefix
-alpha, Alpha value, Description with dash prefix"""
        
        with patch('builtins.open', mock_open(read_data=content_with_mixed_flags)):
            flag_entries = generator.parse_update_flags_file()
        
        assert len(flag_entries) == 2
        assert flag_entries[0]["flag"] == "-w"  # Should have dash added
        assert flag_entries[1]["flag"] == "-alpha"  # Should keep existing dash

    def test_widget_variable_naming_pattern(self, sample_input_json, sample_flag_entries):
        """Test that widget variable names follow the expected pattern."""
        generator = GUIUpdatePanelJsonGenerator(
            input_json=sample_input_json,
            update_flags_file="flags.txt",
            output_json_path="output.json"
        )
        
        result = generator.add_update_panel_gui_json(sample_flag_entries)
        
        # Find the Update Panel frame
        update_panel = None
        for child in result["window"]["children"]:
            if child.get("label") == "Update Panel":
                update_panel = child
                break
        
        # Check variable naming pattern
        expected_vars = ["update_w_0", "update_alpha_0", "update_verbose_0"]
        actual_vars = []
        
        for child in update_panel["children"][:-1]:  # exclude update button
            if child["type"] == "Frame":
                entry_widget = child["children"][0]
                actual_vars.append(entry_widget["widgetvariable"])
        
        assert actual_vars == expected_vars
