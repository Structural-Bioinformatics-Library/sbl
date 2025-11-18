import json
import subprocess
from typing import Dict, List, Optional

from gui_ui2json_help_message_parsers import _HelpMessageParser


##\sbl_add_package_main_class{Plugin_manager, SBL::gui_ui2json_input_panel::GUIInputPanelJsonGenerator ,
##                            Inject an input panel into a GUI JSON based on CLI help text.,
##                            Parses an executable's `--help` output\, filters for a selected set of flags\, and adds corresponding widgets (entries/checkboxes/tooltips) plus a primary **Run** button that uses the help header as a tooltip.
##                       }
class GUIInputPanelJsonGenerator:
    """Inject an input panel into a GUI JSON based on CLI help text.

    The generator parses an executable's `--help` output, filters for a selected
    set of flags, and adds corresponding widgets (entries/checkboxes/tooltips)
    plus a primary **Run** button that uses the help header as a tooltip.

    Attributes:
        app_name: Display name used for the window title and run button label.
        exe: Executable to run with `--help`.
        input_json: Base GUI JSON (must include a Frame labeled "Input Panel").
        flags_file: Path to a newline-separated file of flags to expose.
        post_script: Optional post-analysis script name/path.
        output_json_path: Destination path for the augmented JSON.
    """

    def __init__(
        self,
        app_name: str,
        exe: str,
        input_json: Dict,
        flags_file: str,
        post_script: str,
        output_json_path: str,
    ):
        """Initialize the input panel generator.

        Args:
            app_name: Display name used for the window title and run button label.
            exe: Executable (or script) to interrogate with `--help`.
            input_json: Base GUI JSON (must include a Frame labeled "Input Panel").
            flags_file: Path to a newline-separated file of flags to expose.
            post_script: Optional post-analysis script name/path to store in metadata.
            output_json_path: Destination path for the augmented JSON to write.

        Notes:
            - The `generate()` method will run `<exe> --help` to retrieve help text.
            - The `input_json` object is mutated in-place when widgets are added.
        """
        self.app_name = app_name
        self.exe = exe
        self.input_json = input_json
        self.flags_file = flags_file
        self.post_script = post_script
        self.output_json_path = output_json_path


    @staticmethod
    def find_flag_entry(
        flag_entries: List[Dict], flag_txt_entry: str
    ) -> Optional[Dict]:
        """Return the entry dict for a given flag, if present.

        Args:
            flag_entries: List of dictionaries produced by `parse_help_message`.
            flag_txt_entry: A specific flag string to find (e.g., `"--verbose"`).

        Returns:
            The matching entry dictionary or `None` if not found.
        """
        for entry in flag_entries:
            if flag_txt_entry in entry["flags"]:
                return entry
        return None

    def _escape_for_python_string(self, s: str) -> str:
        """Escape quotes, backslashes, and control chars for Python string literals.

        This is used to embed user-facing text (tooltips, labels) inside
        generated Python source without breaking syntax.
        """
        if s is None:
            return ""
        return (
            s.replace("\\", "\\\\")
            .replace("\n", "\\n")
            .replace("\r", "\\r")
            .replace("\t", "\\t")
            .replace("'", "\\'")
            .replace('"', '\\"')
        )

    def add_input_gui_json(
        self, selected_flags: List[str], flag_entries: List[Dict], header: str
    ) -> Dict:
        """Inject widgets and a Run button into the "Input Panel" frame.

        For each selected flag, a checkbox (no-arg) or an entry + chooser button
        (arg-taking) is created. Descriptions become tooltips on ⓘ  labels.
        Finally, an "Additional options" entry and a **Run** button are appended.

        Args:
            selected_flags: List of flags to expose in the GUI (e.g., `"--input-file"`).
            flag_entries: The parsed entries from `parse_help_message`.
            header: Header text (typically pulled from the help output) used as
                a tooltip on the **Run** button.

        Returns:
            The modified GUI JSON dictionary (same object, mutated in place).
        """
        widgets: List[Dict] = []

        used_names = {}
        for flag in selected_flags:
            entry = self.find_flag_entry(flag_entries, flag)
            if not entry:
                print(f"Warning: Flag '{flag}' not found in help message.")
                print("Available flags:")
                for e in flag_entries:
                    print(f"  {' ,'.join(e['flags'])}")
                continue

            long_flag = next(
                (f for f in entry["flags"] if f.startswith("--")), entry["flags"][0]
            )
            base_name = long_flag.lstrip("-").replace("-", "_")

            if base_name in used_names:
                used_names[base_name] += 1
                var_name = f"{base_name}_{used_names[base_name]}"
            else:
                used_names[base_name] = 0
                var_name = f"{base_name}_{used_names[base_name]}"

            description_raw = entry.get("description", "")
            description = self._escape_for_python_string(description_raw.strip())

            is_file = "file" in long_flag.lower() or "filename" in long_flag.lower() or "fpath" in long_flag.lower() or "user" in long_flag.lower() or "fname" in long_flag.lower()
            is_dir = "dir" in long_flag.lower() or "directory" in long_flag.lower() or "odpath" in long_flag.lower()

            if entry["arg"] is None:
                frame = {
                    "type": "Frame",
                    "layout": "horizontal",
                    "children": [
                        {"type": "Checkbox", "label": long_flag, "flag": long_flag}
                    ],
                }
                if description:
                    frame["children"].append(
                        {"type": "Label", "label": "ⓘ", "hint": description}
                    )
                widgets.append(frame)
            else:
                row = {"type": "Frame", "layout": "horizontal", "children": []}

                entry_widget = {
                    "type": "Entry",
                    "label": long_flag,
                    "flag": long_flag,
                    "widgetvariable": var_name,
                }
                if entry.get("default"):
                    entry_widget["defaultvalue"] = entry["default"]

                row["children"].append(entry_widget)

                if is_file:
                    row["children"].append(
                        {
                            "type": "Button",
                            "label": "Select file",
                            "action": "file_dialog",
                            "widgetvariable": var_name,
                        }
                    )
                    row["children"].append(
                        {
                            "type": "Button",
                            "label": "Load",
                            "action": "load_file_to_viewer",
                            "widgetvariable": var_name,
                        }
                    )
                elif is_dir:
                    row["children"].append(
                        {
                            "type": "Button",
                            "label": "Select dir",
                            "action": "dir_dialog",
                            "widgetvariable": var_name,
                        }
                    )

                if description:
                    row["children"].append(
                        {"type": "Label", "label": "ⓘ", "hint": description}
                    )

                widgets.append(row)

        # Additional options
        widgets.append(
            {
                "type": "Frame",
                "layout": "horizontal",
                "children": [
                    {
                        "type": "Entry",
                        "label": "Additional options",
                        "widgetvariable": "additional_options",
                    },
                    {
                        "type": "Label",
                        "label": "ⓘ",
                        "hint": "Enter any extra command-line flags here. These will be appended as-is.",
                    },
                ],
            }
        )

        # Run button
        widgets.append(
            {
                "type": "Button",
                "label": f"Run {self.app_name} ⓘ",
                "action": "run_command",
                "hint": header,
            }
        )

        self.input_json["window"]["title"] = f"{self.app_name} GUI"

        # Update input panel
        input_panel_found = False
        for child in self.input_json["window"]["children"]:
            if child.get("type") == "Frame" and child.get("label") == "Input Panel":
                child["children"] = widgets
                input_panel_found = True
                break

        if not input_panel_found:
            print("Warning: 'Input Panel' frame not found in JSON.")

        self.input_json["metadata"] = {
            "exe_name": self.exe,
            "post_script": self.post_script,
        }

        return self.input_json

    def generate(self):
        """Run the full process and write the resulting JSON to disk.

        Steps:
          1. Execute `<exe> --help` and parse the output.
          2. Read selected flags from `flags_file`.
          3. Mutate `input_json` via `add_input_gui_json`.
          4. Write the final JSON to `output_json_path`.

        Prints warnings for recoverable issues (e.g., unknown flags), and raises
        no exceptions for help execution errors to keep CLI usage ergonomic.
        """
        try:
            result = subprocess.run(
                [self.exe, "--help"],
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                text=True,
            )
            help_text = result.stdout
            
            if not help_text.strip():
                print(f"Error running help on {self.exe}: No output captured")
                return
                
        except Exception as e:
            print(f"Error running help on {self.exe}: {e}")
            return
        
        print("Help message successfully retrieved:")

        exe_type = self.exe.lower()
        if exe_type.endswith(".py"):
            print("Parsing help message as Python argparse format.")
            header, flag_entries = _HelpMessageParser.parse_help_message_py(help_text)
        else:
            print("Parsing help message as C/C++ style format.")
            header, flag_entries = _HelpMessageParser.parse_help_message(help_text)

        with open(self.flags_file) as f:
            selected_flags = [line.strip() for line in f if line.strip()]

        updated_json = self.add_input_gui_json(selected_flags, flag_entries, header)

        with open(self.output_json_path, "w") as f:
            json.dump(updated_json, f, indent=2)

        print(
            f"GUI layout (with input panel details added) saved to {self.output_json_path}"
        )