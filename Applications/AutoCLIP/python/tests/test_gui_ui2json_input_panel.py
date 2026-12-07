import os
import sys
import pytest
import json
import tempfile
import subprocess
from unittest.mock import patch, mock_open, MagicMock

# Ensure the package root (Applications/AutoCLIP/python) is on sys.path
THIS_DIR = os.path.dirname(__file__)
PKG_ROOT = os.path.abspath(os.path.join(THIS_DIR, os.pardir))
if PKG_ROOT not in sys.path:
    sys.path.insert(0, PKG_ROOT)

from SBL.gui_ui2json_input_panel import GUIInputPanelJsonGenerator


@pytest.fixture
def sample_input_json():
    """Sample input JSON with an Input Panel frame."""
    return {
        "window": {
            "title": "Original Title",
            "children": [
                {
                    "type": "Frame",
                    "label": "Input Panel",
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
    """Sample flag entries from help message parsing."""
    return [
        {
            "flags": ["--input-file", "-i"],
            "arg": "arg",
            "default": None,
            "description": "Input PDB file path"
        },
        {
            "flags": ["--output-dir", "-o"],
            "arg": "arg", 
            "default": "/tmp",
            "description": "Output directory for results"
        },
        {
            "flags": ["--verbose", "-v"],
            "arg": None,
            "default": None,
            "description": "Enable verbose output"
        },
        {
            "flags": ["--config-file"],
            "arg": "arg",
            "default": "config.ini",
            "description": "Configuration file to use"
        },
        {
            "flags": ["--user-data"],
            "arg": "arg",
            "default": None,
            "description": "User data file path"
        }
    ]


@pytest.fixture
def sample_help_text():
    """Sample help text output."""
    return """
MyApp v1.0 - A sample application for testing

This application processes molecular data and generates reports.

Options:
  --input-file, -i <file>     Input PDB file path
  --output-dir, -o <dir>      Output directory for results (default: /tmp)
  --verbose, -v               Enable verbose output
  --config-file <file>        Configuration file to use (default: config.ini)
  --user-data <file>          User data file path
"""


class TestGUIInputPanelJsonGenerator:
    """Test suite for GUIInputPanelJsonGenerator class."""

    def test_init(self, sample_input_json):
        """Test initialization of GUIInputPanelJsonGenerator."""
        generator = GUIInputPanelJsonGenerator(
            app_name="TestApp",
            exe="test_exe",
            input_json=sample_input_json,
            flags_file="flags.txt",
            post_script="post.py",
            output_json_path="output.json"
        )
        
        assert generator.app_name == "TestApp"
        assert generator.exe == "test_exe"
        assert generator.input_json == sample_input_json
        assert generator.flags_file == "flags.txt"
        assert generator.post_script == "post.py"
        assert generator.output_json_path == "output.json"

    def test_find_flag_entry(self, sample_flag_entries):
        """Test finding flag entries by flag name."""
        # Test finding existing flags
        entry = GUIInputPanelJsonGenerator.find_flag_entry(sample_flag_entries, "--input-file")
        assert entry is not None
        assert "--input-file" in entry["flags"]
        assert "-i" in entry["flags"]
        
        entry = GUIInputPanelJsonGenerator.find_flag_entry(sample_flag_entries, "-v")
        assert entry is not None
        assert "--verbose" in entry["flags"]
        assert "-v" in entry["flags"]
        
        # Test finding non-existing flag
        entry = GUIInputPanelJsonGenerator.find_flag_entry(sample_flag_entries, "--nonexistent")
        assert entry is None

    def test_escape_for_python_string(self, sample_input_json):
        """Test string escaping for Python literals."""
        generator = GUIInputPanelJsonGenerator(
            app_name="TestApp",
            exe="test_exe", 
            input_json=sample_input_json,
            flags_file="flags.txt",
            post_script="post.py",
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

    def test_add_input_gui_json_checkbox_flags(self, sample_input_json, sample_flag_entries):
        """Test adding checkbox widgets for flags without arguments."""
        generator = GUIInputPanelJsonGenerator(
            app_name="TestApp",
            exe="test_exe",
            input_json=sample_input_json,
            flags_file="flags.txt", 
            post_script="post.py",
            output_json_path="output.json"
        )
        
        selected_flags = ["--verbose"]
        header = "TestApp v1.0 - A sample application"
        
        result = generator.add_input_gui_json(selected_flags, sample_flag_entries, header)
        
        # Check window title was updated
        assert result["window"]["title"] == "TestApp GUI"
        
        # Check metadata was added
        assert "metadata" in result
        assert result["metadata"]["exe_name"] == "test_exe"
        assert result["metadata"]["post_script"] == "post.py"
        
        # Find the Input Panel frame
        input_panel = None
        for child in result["window"]["children"]:
            if child.get("label") == "Input Panel":
                input_panel = child
                break
        
        assert input_panel is not None
        assert len(input_panel["children"]) == 3  # checkbox, additional options, run button
        
        # Check checkbox widget
        checkbox_frame = input_panel["children"][0]
        assert checkbox_frame["type"] == "Frame"
        assert checkbox_frame["layout"] == "horizontal"
        assert len(checkbox_frame["children"]) == 2  # checkbox + info label
        
        checkbox = checkbox_frame["children"][0]
        assert checkbox["type"] == "Checkbox"
        assert checkbox["label"] == "--verbose"
        assert checkbox["flag"] == "--verbose"
        
        info_label = checkbox_frame["children"][1]
        assert info_label["type"] == "Label"
        assert info_label["label"] == "ⓘ"
        assert info_label["hint"] == "Enable verbose output"

    def test_add_input_gui_json_entry_flags(self, sample_input_json, sample_flag_entries):
        """Test adding entry widgets for flags with arguments."""
        generator = GUIInputPanelJsonGenerator(
            app_name="TestApp",
            exe="test_exe",
            input_json=sample_input_json,
            flags_file="flags.txt",
            post_script="post.py", 
            output_json_path="output.json"
        )
        
        selected_flags = ["--output-dir"]
        header = "TestApp v1.0 - A sample application"
        
        result = generator.add_input_gui_json(selected_flags, sample_flag_entries, header)
        
        # Find the Input Panel frame
        input_panel = None
        for child in result["window"]["children"]:
            if child.get("label") == "Input Panel":
                input_panel = child
                break
        
        assert input_panel is not None
        assert len(input_panel["children"]) == 3  # entry row, additional options, run button
        
        # Check entry widget row
        entry_frame = input_panel["children"][0]
        assert entry_frame["type"] == "Frame"
        assert entry_frame["layout"] == "horizontal"
        assert len(entry_frame["children"]) == 3  # entry + dir button + info label
        
        entry = entry_frame["children"][0]
        assert entry["type"] == "Entry"
        assert entry["label"] == "--output-dir"
        assert entry["flag"] == "--output-dir"
        assert entry["widgetvariable"] == "output_dir_0"
        assert entry["defaultvalue"] == "/tmp"
        
        dir_button = entry_frame["children"][1]
        assert dir_button["type"] == "Button"
        assert dir_button["label"] == "Select dir"
        assert dir_button["action"] == "dir_dialog"
        assert dir_button["widgetvariable"] == "output_dir_0"

    def test_add_input_gui_json_prefix_dir_has_no_dir_button(self, sample_input_json, sample_flag_entries):
        """Test that --prefix-dir stays editable without a directory picker."""
        generator = GUIInputPanelJsonGenerator(
            app_name="TestApp",
            exe="test_exe",
            input_json=sample_input_json,
            flags_file="flags.txt",
            post_script="post.py",
            output_json_path="output.json"
        )

        flag_entries = sample_flag_entries + [
            {
                "flags": ["--prefix-dir"],
                "arg": "arg",
                "default": "",
                "description": "Relative prefix directory for output files"
            }
        ]

        result = generator.add_input_gui_json(["--prefix-dir"], flag_entries, "TestApp v1.0")

        input_panel = None
        for child in result["window"]["children"]:
            if child.get("label") == "Input Panel":
                input_panel = child
                break

        assert input_panel is not None
        entry_frame = input_panel["children"][0]
        entry = entry_frame["children"][0]
        assert entry["type"] == "Entry"
        assert entry["label"] == "--prefix-dir"
        assert entry["widgetvariable"] == "prefix_dir_0"
        assert not any(child["type"] == "Button" for child in entry_frame["children"])

    def test_add_input_gui_json_file_flags(self, sample_input_json, sample_flag_entries):
        """Test adding file selection widgets for file-related flags."""
        generator = GUIInputPanelJsonGenerator(
            app_name="TestApp",
            exe="test_exe",
            input_json=sample_input_json,
            flags_file="flags.txt",
            post_script="post.py",
            output_json_path="output.json"
        )
        
        selected_flags = ["--input-file", "--user-data"]
        header = "TestApp v1.0 - A sample application"
        
        result = generator.add_input_gui_json(selected_flags, sample_flag_entries, header)
        
        # Find the Input Panel frame
        input_panel = None
        for child in result["window"]["children"]:
            if child.get("label") == "Input Panel":
                input_panel = child
                break
        
        assert input_panel is not None
        assert len(input_panel["children"]) == 4  # 2 entry rows, additional options, run button
        
        # Check first file entry (input-file)
        input_file_frame = input_panel["children"][0]
        assert len(input_file_frame["children"]) == 4  # entry + select file + load + info
        
        entry = input_file_frame["children"][0]
        assert entry["type"] == "Entry"
        assert entry["label"] == "--input-file"
        assert entry["widgetvariable"] == "input_file_0"
        
        select_button = input_file_frame["children"][1]
        assert select_button["type"] == "Button"
        assert select_button["label"] == "Select file"
        assert select_button["action"] == "file_dialog"
        
        load_button = input_file_frame["children"][2]
        assert load_button["type"] == "Button"
        assert load_button["label"] == "Load"
        assert load_button["action"] == "load_file_to_viewer"

    def test_add_input_gui_json_additional_options_and_run_button(self, sample_input_json, sample_flag_entries):
        """Test that additional options entry and run button are always added."""
        generator = GUIInputPanelJsonGenerator(
            app_name="TestApp",
            exe="test_exe",
            input_json=sample_input_json,
            flags_file="flags.txt",
            post_script="post.py",
            output_json_path="output.json"
        )
        
        selected_flags = ["--verbose"]
        header = "TestApp v1.0 - A sample application"
        
        result = generator.add_input_gui_json(selected_flags, sample_flag_entries, header)
        
        # Find the Input Panel frame
        input_panel = None
        for child in result["window"]["children"]:
            if child.get("label") == "Input Panel":
                input_panel = child
                break
        
        assert input_panel is not None
        children = input_panel["children"]
        
        # Check additional options (second to last)
        additional_frame = children[-2]
        assert additional_frame["type"] == "Frame"
        assert additional_frame["layout"] == "horizontal"
        assert len(additional_frame["children"]) == 2
        
        additional_entry = additional_frame["children"][0]
        assert additional_entry["type"] == "Entry"
        assert additional_entry["label"] == "Additional options"
        assert additional_entry["widgetvariable"] == "additional_options"
        
        additional_info = additional_frame["children"][1]
        assert additional_info["type"] == "Label"
        assert additional_info["label"] == "ⓘ"
        assert "extra command-line flags" in additional_info["hint"]
        
        # Check run button (last)
        run_button = children[-1]
        assert run_button["type"] == "Button"
        assert run_button["label"] == "Run TestApp ⓘ"
        assert run_button["action"] == "run_command"
        assert run_button["hint"] == header

    def test_add_input_gui_json_duplicate_variable_names(self, sample_input_json):
        """Test handling of duplicate variable names."""
        generator = GUIInputPanelJsonGenerator(
            app_name="TestApp",
            exe="test_exe",
            input_json=sample_input_json,
            flags_file="flags.txt",
            post_script="post.py",
            output_json_path="output.json"
        )
        
        # Create flag entries with similar names that could create duplicates
        flag_entries = [
            {
                "flags": ["--input-file"],
                "arg": "arg",
                "default": None,
                "description": "First input file"
            }
        ]
        
        selected_flags = ["--input-file", "--input-file"]
        header = "TestApp v1.0"
        
        result = generator.add_input_gui_json(selected_flags, flag_entries, header)
        
        # Find the Input Panel frame
        input_panel = None
        for child in result["window"]["children"]:
            if child.get("label") == "Input Panel":
                input_panel = child
                break
        
        # Check that variable names are unique
        var_names = []
        for child in input_panel["children"][:-2]:  # exclude additional options and run button
            if child["type"] == "Frame":
                for widget in child["children"]:
                    if widget.get("widgetvariable"):
                        var_names.append(widget["widgetvariable"])
        
        assert len(set(var_names)) == 2
        assert "input_file_0" in var_names
        assert "input_file_1" in var_names

    def test_add_input_gui_json_missing_flag(self, sample_input_json, sample_flag_entries, capsys):
        """Test handling of missing flags with warning output."""
        generator = GUIInputPanelJsonGenerator(
            app_name="TestApp",
            exe="test_exe",
            input_json=sample_input_json,
            flags_file="flags.txt",
            post_script="post.py",
            output_json_path="output.json"
        )
        
        selected_flags = ["--nonexistent-flag", "--verbose"]
        header = "TestApp v1.0"
        
        result = generator.add_input_gui_json(selected_flags, sample_flag_entries, header)
        
        # Check that warning was printed
        captured = capsys.readouterr()
        assert "Warning: Flag '--nonexistent-flag' not found" in captured.out
        assert "Available flags:" in captured.out
        
        # Check that valid flag was still processed
        input_panel = None
        for child in result["window"]["children"]:
            if child.get("label") == "Input Panel":
                input_panel = child
                break
        
        assert input_panel is not None
        # Should have: checkbox for --verbose, additional options, run button = 3 items
        assert len(input_panel["children"]) == 3

    def test_add_input_gui_json_missing_input_panel(self, sample_flag_entries, capsys):
        """Test handling when Input Panel frame is missing."""
        input_json = {
            "window": {
                "title": "Original Title",
                "children": [
                    {
                        "type": "Frame",
                        "label": "Some Other Panel",
                        "children": []
                    }
                ]
            }
        }
        
        generator = GUIInputPanelJsonGenerator(
            app_name="TestApp",
            exe="test_exe",
            input_json=input_json,
            flags_file="flags.txt",
            post_script="post.py",
            output_json_path="output.json"
        )
        
        selected_flags = ["--verbose"]
        header = "TestApp v1.0"
        
        result = generator.add_input_gui_json(selected_flags, sample_flag_entries, header)
        
        # Check that warning was printed
        captured = capsys.readouterr()
        assert "Warning: 'Input Panel' frame not found in JSON." in captured.out
        
        # Check that metadata was still added
        assert "metadata" in result
        assert result["window"]["title"] == "TestApp GUI"

    @patch('SBL.gui_ui2json_input_panel._HelpMessageParser.introspect_argparse', return_value=None)
    @patch('subprocess.run')
    @patch('builtins.open', new_callable=mock_open, read_data="--verbose\n--input-file\n")
    def test_generate_success(self, mock_file, mock_subprocess, mock_introspect, sample_input_json, sample_help_text):
        """Test successful generation with mocked subprocess and file operations."""
        # Mock successful subprocess execution
        mock_result = MagicMock()
        mock_result.stdout = sample_help_text
        mock_subprocess.return_value = mock_result
        
        with tempfile.TemporaryDirectory() as temp_dir:
            flags_file = os.path.join(temp_dir, "flags.txt")
            output_file = os.path.join(temp_dir, "output.json")
            
            generator = GUIInputPanelJsonGenerator(
                app_name="TestApp",
                exe="test_exe.py",
                input_json=sample_input_json,
                flags_file=flags_file,
                post_script="post.py",
                output_json_path=output_file
            )
            
            # Mock the open calls for both reading flags and writing output
            def mock_open_side_effect(*args, **kwargs):
                if args[0] == flags_file:
                    return mock_open(read_data="--verbose\n--input-file\n")(*args, **kwargs)
                elif args[0] == output_file:
                    return mock_open()(*args, **kwargs)
                else:
                    return mock_open()(*args, **kwargs)
            
            with patch('builtins.open', side_effect=mock_open_side_effect):
                generator.generate()
            
            # Verify subprocess was called correctly
            mock_subprocess.assert_called_once_with(
                ["test_exe.py", "--help"],
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                text=True
            )

    @patch('subprocess.run')
    def test_generate_subprocess_error(self, mock_subprocess, sample_input_json, capsys):
        """Test generation when subprocess fails."""
        # Mock subprocess failure
        mock_subprocess.side_effect = Exception("Command failed")
        
        generator = GUIInputPanelJsonGenerator(
            app_name="TestApp", 
            exe="test_exe",
            input_json=sample_input_json,
            flags_file="flags.txt",
            post_script="post.py",
            output_json_path="output.json"
        )
        
        generator.generate()
        
        # Check that error was printed and function returned early
        captured = capsys.readouterr()
        assert "Error running help on test_exe: Command failed" in captured.out

    @patch('subprocess.run')
    def test_generate_empty_help_output(self, mock_subprocess, sample_input_json, capsys):
        """Test generation when help command produces no output."""
        # Mock subprocess with empty output
        mock_result = MagicMock()
        mock_result.stdout = ""
        mock_subprocess.return_value = mock_result
        
        generator = GUIInputPanelJsonGenerator(
            app_name="TestApp",
            exe="test_exe",
            input_json=sample_input_json,
            flags_file="flags.txt",
            post_script="post.py", 
            output_json_path="output.json"
        )
        
        generator.generate()
        
        # Check that error was printed and function returned early
        captured = capsys.readouterr()
        assert "Error running help on test_exe: No output captured" in captured.out

    @patch('subprocess.run')
    @patch('SBL.gui_ui2json_input_panel._HelpMessageParser.parse_help_message_py')
    def test_generate_python_exe_detection(self, mock_parser_py, mock_subprocess, sample_input_json):
        """Test that Python executables use the Python parser."""
        # Mock successful subprocess execution
        mock_result = MagicMock()
        mock_result.stdout = "sample help text"
        mock_subprocess.return_value = mock_result
        
        # Mock parser return values
        mock_parser_py.return_value = ("Header", [])
        
        with patch('builtins.open', mock_open(read_data="--verbose\n")):
            generator = GUIInputPanelJsonGenerator(
                app_name="TestApp",
                exe="test_script.py",  # Python executable
                input_json=sample_input_json,
                flags_file="flags.txt",
                post_script="post.py",
                output_json_path="output.json"
            )
            
            generator.generate()
        
        # Verify Python parser was called
        mock_parser_py.assert_called_once_with("sample help text")

    @patch('subprocess.run')
    @patch('SBL.gui_ui2json_input_panel._HelpMessageParser.parse_help_message')
    def test_generate_cpp_exe_detection(self, mock_parser_cpp, mock_subprocess, sample_input_json):
        """Test that non-Python executables use the C++ parser."""
        # Mock successful subprocess execution
        mock_result = MagicMock()
        mock_result.stdout = "sample help text"
        mock_subprocess.return_value = mock_result
        
        # Mock parser return values
        mock_parser_cpp.return_value = ("Header", [])
        
        with patch('builtins.open', mock_open(read_data="--verbose\n")):
            generator = GUIInputPanelJsonGenerator(
                app_name="TestApp",
                exe="test_exe",  # Non-Python executable
                input_json=sample_input_json,
                flags_file="flags.txt",
                post_script="post.py",
                output_json_path="output.json"
            )
            
            generator.generate()
        
        # Verify C++ parser was called
        mock_parser_cpp.assert_called_once_with("sample help text")

    def test_integration_end_to_end(self, sample_flag_entries):
        """Integration test with real file operations."""
        with tempfile.TemporaryDirectory() as temp_dir:
            # Create test files
            flags_file = os.path.join(temp_dir, "flags.txt")
            output_file = os.path.join(temp_dir, "output.json")
            
            # Write flags file
            with open(flags_file, 'w') as f:
                f.write("--verbose\n--input-file\n--output-dir\n")
            
            # Prepare input JSON
            input_json = {
                "window": {
                    "title": "Original Title",
                    "children": [
                        {
                            "type": "Frame", 
                            "label": "Input Panel",
                            "children": []
                        }
                    ]
                }
            }
            
            generator = GUIInputPanelJsonGenerator(
                app_name="IntegrationTest",
                exe="test_exe",
                input_json=input_json,
                flags_file=flags_file,
                post_script="integration_post.py",
                output_json_path=output_file
            )
            
            # Test the add_input_gui_json method directly (skipping subprocess)
            selected_flags = ["--verbose", "--input-file", "--output-dir"]
            header = "Integration Test Application v1.0"
            
            result = generator.add_input_gui_json(selected_flags, sample_flag_entries, header)
            
            # Write result to file
            with open(output_file, 'w') as f:
                json.dump(result, f, indent=2)
            
            # Verify output file was created and has expected content
            assert os.path.exists(output_file)
            
            with open(output_file, 'r') as f:
                loaded_json = json.load(f)
            
            assert loaded_json["window"]["title"] == "IntegrationTest GUI"
            assert "metadata" in loaded_json
            assert loaded_json["metadata"]["exe_name"] == "test_exe"
            assert loaded_json["metadata"]["post_script"] == "integration_post.py"
            
            # Find input panel and verify widgets were added
            input_panel = None
            for child in loaded_json["window"]["children"]:
                if child.get("label") == "Input Panel":
                    input_panel = child
                    break
            
            assert input_panel is not None
            assert len(input_panel["children"]) == 5  # 3 flag widgets + additional options + run button
