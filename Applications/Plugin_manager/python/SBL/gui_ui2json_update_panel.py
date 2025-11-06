import json
from typing import Dict, List, Optional


##\sbl_add_package_main_class{Plugin_manager, SBL::gui_ui2json_update_panel::GUIUpdatePanelJsonGenerator ,
##                            Inject an "Update Panel" into an existing GUI JSON.,
##                            Reads an `update_area_flags.txt`-style file and adds corresponding widgets.
##                       }
class GUIUpdatePanelJsonGenerator:
    """Inject an "Update Panel" into an existing GUI JSON.

    This reads an `update_area_flags.txt`-style file where each line describes a
    parameter to expose in the Update Panel:

        -w, Label, Description

    Each entry becomes a row composed of an Entry (labeled), plus an info icon
    (ⓘ) that shows the description. An "Update Results" button is appended to
    the bottom to re-run post-analysis with the new parameters.

    Attributes:
        input_json: GUI JSON (may include a Frame labeled "Update Panel").
        update_flags_file: Path to a file containing update-area flags with format: flag, label, description.
        output_json_path: Destination path for the augmented JSON.
    """
    
    def __init__(
        self,
        input_json: Dict,
        update_flags_file: str,
        output_json_path: str,
    ):
        """Initialize the update panel generator.

        Args:
            input_json: The base GUI JSON to modify in-place.
            update_flags_file: File path containing lines of the form
                `-flag, Label, Description` (commas separate the 3 fields).
            output_json_path: Destination JSON file path for the result.
        """
        self.input_json = input_json
        self.update_flags_file = update_flags_file
        self.output_json_path = output_json_path

    def _escape_for_python_string(self, s: Optional[str]) -> str:
        """Escape quotes, backslashes, and control chars for safe embedding.

        Parameters
        ----------
        s : str | None
            Raw string to escape; ``None`` yields an empty string.

        Returns
        -------
        str
            Escaped representation suitable for inclusion in JSON or generated
            Python code.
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

    def parse_update_flags_file(self) -> List[Dict]:
        """Parse the update-area flags file to extract flag entries.

        Expected format per line: `-flag, Label, Description`.

        Returns:
            A list of dicts with keys: `flag`, `label`, `description`.

        Error handling:
            - Ignores blank lines and lines starting with `#`.
            - Prints a warning for malformed lines and continues.
            - Prints a warning if the file cannot be found.
        """
        flag_entries = []
        
        try:
            with open(self.update_flags_file, 'r') as f:
                for line_num, line in enumerate(f, 1):
                    line = line.strip()
                    
                    if not line or line.startswith('#'):
                        continue
                    
                    parts = [part.strip() for part in line.split(',', 2)]
                    if len(parts) != 3:
                        print(f"Warning: Line {line_num} in {self.update_flags_file} has incorrect format. Expected: flag, label, description")
                        continue
                    
                    flag, label, description = parts
                    
                    if not flag.startswith('-'):
                        flag = f'-{flag}'
                    
                    flag_entries.append({
                        'flag': flag,
                        'label': label,
                        'description': description
                    })
                    
        except FileNotFoundError:
            print(f"Warning: Update-area flags file not found: {self.update_flags_file}")
        except Exception as e:
            print(f"Error reading update-area flags file: {e}")
            
        return flag_entries

    def add_update_panel_gui_json(self, flag_entries: List[Dict]) -> Dict:
        """Inject widgets and an Update button into the "Update Panel" frame.

        For each flag entry, creates a Label + Entry + Info Icon (ⓘ) with tooltip.
        Finally, adds an "Update Results" button.

        Args:
            flag_entries: List of flag dictionaries with `flag`, `label`, and `description`.

        Returns:
            The modified GUI JSON dictionary (same object, mutated in place).

        Side effects:
            - Mutates `self.input_json` by replacing the children of the "Update Panel".
        """
        widgets: List[Dict] = []
        
        used_names = {}
        for entry in flag_entries:
            flag = entry['flag']
            label = entry['label']
            description = self._escape_for_python_string(entry.get('description', '').strip())
            
            base_name = flag.lstrip('-').replace('-', '_')
            
            # Handle duplicate names and add update_ prefix
            if base_name in used_names:
                used_names[base_name] += 1
                var_name = f"update_{base_name}_{used_names[base_name]}"
            else:
                used_names[base_name] = 0
                var_name = f"update_{base_name}_{used_names[base_name]}"
            
            # Create a horizontal frame with Label + Entry + Info Icon
            row = {
                "type": "Frame",
                "layout": "horizontal",
                "children": [
                    {
                        "type": "Entry",
                        "label": label,
                        "flag": flag,
                        "widgetvariable": var_name
                    },
                    {
                        "type": "Label",
                        "label": "ⓘ",
                        "hint": description
                    }
                ]
            }
            
            widgets.append(row)
        
        # Add Update button
        widgets.append({
            "type": "Button",
            "label": f"Update Results",
            "action": "update_analysis",
            "hint": "Update post-analysis results with the specified parameters"
        })
        
        update_panel_found = False
        for child in self.input_json["window"]["children"]:
            if child.get("type") == "Frame" and child.get("label") == "Update Panel":
                child["children"] = widgets
                update_panel_found = True
                break
        
        if not update_panel_found:
            print("Warning: 'Update Panel' frame not found in JSON.")
        
        return self.input_json

    def generate(self):
        """Run the full process and write the resulting JSON to disk.

        Steps:
          1. Parse update-area flags from file.
          2. Mutate `input_json` via `add_update_panel_gui_json`.
          3. Write the final JSON to `output_json_path`.

        Prints user-friendly warnings for recoverable issues and returns early
        if no valid flags are found.
        """
        flag_entries = self.parse_update_flags_file()

        if not flag_entries:
            print(f"No valid flag entries found in {self.update_flags_file}")
            return
        
        updated_json = self.add_update_panel_gui_json(flag_entries)
        
        with open(self.output_json_path, "w") as f:
            json.dump(updated_json, f, indent=2)
        
        print(f"GUI layout (with update panel details added) saved to {self.output_json_path}")
        print(f"Added {len(flag_entries)} update parameters to the Update Panel")