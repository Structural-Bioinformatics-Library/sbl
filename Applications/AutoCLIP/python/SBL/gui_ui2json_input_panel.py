import json
import re
import shutil
import subprocess
from typing import Dict, List, Optional

from gui_ui2json_help_message_parsers import _HelpMessageParser


##\sbl_add_package_main_class{AutoCLIP, SBL::gui_ui2json_input_panel::GUIInputPanelJsonGenerator ,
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
        add_additional_options: bool = True,
    ):
        """Initialize the input panel generator.

        Args:
            app_name: Display name used for the window title and run button label.
            exe: Executable (or script) to interrogate with `--help`.
            input_json: Base GUI JSON (must include a Frame labeled "Input Panel").
            flags_file: Path to a newline-separated file of flags to expose.
            post_script: Optional post-analysis script name/path to store in metadata.
            output_json_path: Destination path for the augmented JSON to write.
            add_additional_options: When True (default), append a free-text
                "Additional options" field to the input panel.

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
        self.add_additional_options = add_additional_options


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
        self, selected_flags: List, flag_entries: List[Dict], header: str
    ) -> Dict:
        """Inject widgets and a Run button into the "Input Panel" frame.

        For each selected flag, a checkbox (no-arg) or an entry + chooser button
        (arg-taking) is created. Descriptions become tooltips on ⓘ  labels.
        Finally, an "Additional options" entry and a **Run** button are appended.

        ``selected_flags`` can be one of:

        - A simple flag string (backward compatible), e.g. "--input-file".
        - A dict of the form::

              {"flag": "--input-file",
               "info": "help text override or empty",
               "default": "override default value or empty",
               "entry_type": "isInputStructure|isOutputDir|..."}

          When provided, non-empty overrides coming from the flags file take
          precedence over values parsed from the executable help message.

        Args:
            selected_flags: List of flag specifications to expose in the GUI.
            flag_entries: The parsed entries from `parse_help_message`.
            header: Header text (typically pulled from the help output) used as
                a tooltip on the **Run** button.

        Returns:
            The modified GUI JSON dictionary (same object, mutated in place).
        """
        widgets: List[Dict] = []

        used_names = {}
        for flag_spec in selected_flags:
            # Backward compatibility: allow items to be either a bare flag
            # string or a dict with overrides coming from selected_flags.txt.
            if isinstance(flag_spec, dict):
                flag_txt = (flag_spec.get("flag") or "").strip()
                info_override = (flag_spec.get("info") or "").strip()
                default_override = (flag_spec.get("default") or "").strip()
                entry_type = (flag_spec.get("entry_type") or "").strip()
            else:
                flag_txt = str(flag_spec).strip()
                info_override = ""
                default_override = ""
                entry_type = ""

            if not flag_txt:
                continue

            entry = self.find_flag_entry(flag_entries, flag_txt)
            if not entry:
                print(f"Warning: Flag '{flag_txt}' not found in help message.")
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

            # Info message: allow overrides from selected_flags.txt when
            # provided; otherwise fall back to parsed help description.
            if info_override:
                description_raw = info_override
            else:
                description_raw = entry.get("description", "")
            # The help default is shown in the tooltip: it is prefilled below
            # only where it is safe to (see effective_default).
            help_default = (entry.get("default") or "").strip()
            if entry["arg"] is not None and help_default and help_default != "[]" \
                    and help_default not in description_raw:
                description_raw = f"{description_raw.strip()} (default: {help_default})".strip()
            description = self._escape_for_python_string(description_raw.strip())

            is_file = "file" in long_flag.lower() or "filename" in long_flag.lower() or "fpath" in long_flag.lower() or "user" in long_flag.lower() or "fname" in long_flag.lower()
            is_dir = "dir" in long_flag.lower() or "directory" in long_flag.lower() or "odpath" in long_flag.lower()

            # Entry type can be used by frontends to specialise behaviour.
            # We also interpret some known types to refine file/dir handling.
            #
            # "isChoice:<v1>|<v2>|..." turns the widget into a drop-down list.
            # Values declared here win over the ones parsed from the help
            # message, which is the only way to get a drop-down for C++
            # executables (boost::program_options carries no choice metadata).
            choices = []
            if entry_type.startswith("isChoice:"):
                choices = [c.strip() for c in entry_type[len("isChoice:"):].split("|") if c.strip()]
                entry_type = "isChoice"
            elif not entry_type and entry.get("choices"):
                choices = list(entry["choices"])

            # "isSpin:<min>|<max>|<step>" turns the widget into a spin box.
            # Empty min or max mean "unbounded on that side"; an integer step
            # yields an integer spin box. argparse never publishes the bounds
            # of a "type" validator, so they must be declared here.
            spin = None
            if entry_type.startswith("isSpin:"):
                bounds = (entry_type[len("isSpin:"):].split("|") + ["", "", ""])[:3]
                spin = {}
                for key, raw in zip(("min", "max", "step"), bounds):
                    raw = raw.strip()
                    if raw:
                        try:
                            spin[key] = float(raw)
                        except ValueError:
                            print(
                                f"Warning: flag '{flag_txt}': ignoring non-numeric "
                                f"isSpin {key} {raw!r}"
                            )
                entry_type = "isSpin"

            # A numeric argparse option (type=int/float, one value, numeric
            # default) becomes a spin box: the widget then only accepts
            # numbers. Its value is always passed, which is why a numeric
            # default is required. A declaration in selected_flags.txt wins.
            if (
                spin is None and not choices and not entry_type
                and entry.get("type") in ("int", "float") and entry.get("nargs") is None
                and re.fullmatch(r"[-+]?(\d+\.?\d*|\.\d+)([eE][-+]?\d+)?", help_default or "")
            ):
                spin = {"step": 1.0 if entry["type"] == "int" else 0.1}

            if entry_type == "isInputStructure":
                is_file = True
            elif entry_type == "isOutputDir":
                is_dir = True
            # The plugin looks for the results in the output location.
            is_output_location = is_dir
            if long_flag == "--prefix-dir":
                is_dir = False
            if choices or spin is not None:
                # Neither a drop-down list nor a spin box has a file/directory
                # browser attached.
                is_file = is_dir = False

            if entry["arg"] is None:
                checkbox_widget = {
                    "type": "Checkbox",
                    "label": long_flag,
                    "flag": long_flag,
                }

                # Default value for checkboxes: allow overrides from
                # selected_flags.txt. Interprets common truthy/falsey strings.
                if default_override:
                    low = default_override.lower()
                    if low in {"1", "true", "yes", "on", "y", "t"}:
                        checkbox_widget["defaultvalue"] = True
                    elif low in {"0", "false", "no", "off", "n", "f"}:
                        checkbox_widget["defaultvalue"] = False

                frame = {
                    "type": "Frame",
                    "layout": "horizontal",
                    "children": [checkbox_widget],
                }
                if description:
                    frame["children"].append(
                        {"type": "Label", "label": "ⓘ", "hint": description}
                    )
                widgets.append(frame)
            else:
                row = {"type": "Frame", "layout": "horizontal", "children": []}

                if choices:
                    widget_type = "Combobox"
                elif spin is not None:
                    widget_type = "Spinbox"
                else:
                    widget_type = "Entry"
                entry_widget = {
                    "type": widget_type,
                    "label": long_flag,
                    "flag": long_flag,
                    "widgetvariable": var_name,
                }
                if choices:
                    entry_widget["values"] = choices
                if spin is not None:
                    for key in ("min", "max", "step"):
                        if key in spin:
                            entry_widget[key] = spin[key]
                # Default value: override from selected_flags.txt when
                # provided; otherwise fall back to parsed default.
                # Default value: an override from selected_flags.txt is always
                # used. A default read from the help text may be prose (e.g.
                # "(default: all)"), which the CLI would reject if it were passed:
                # when the option is left empty, the CLI applies its own default.
                # So the help default is prefilled only when it is a valid value
                # (one of the choices, or a number) or names the output location,
                # which the plugin needs to find the results.
                effective_default = None
                if default_override:
                    effective_default = default_override
                elif help_default:
                    is_number = re.fullmatch(
                        r"[-+]?(\d+\.?\d*|\.\d+)([eE][-+]?\d+)?", help_default
                    ) is not None
                    if choices:
                        prefill = help_default in choices
                    else:
                        prefill = is_number or (spin is None and is_output_location)
                    if prefill:
                        effective_default = help_default

                if effective_default is not None and effective_default != "[]":
                    entry_widget["defaultvalue"] = effective_default

                if entry_type:
                    entry_widget["entry_type"] = entry_type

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

        # Additional options: a free-text field whose content is appended as-is
        # to the command. Skipped when the caller passes
        # add_additional_options=False, e.g. because every useful flag of the
        # executable is already exposed as its own widget.
        if self.add_additional_options:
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

    def _is_python_script(self) -> bool:
        """True if the executable is a Python script (``.py`` or a python shebang)."""
        if self.exe.lower().endswith(".py"):
            return True
        path = shutil.which(self.exe) or self.exe
        try:
            with open(path, "rb") as f:
                first = f.readline(200)
        except OSError:
            return False
        return first.startswith(b"#!") and b"python" in first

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
        if exe_type.endswith(".py") or _HelpMessageParser.looks_like_argparse(help_text):
            print("Parsing help message as Python argparse format.")
            header, flag_entries = _HelpMessageParser.parse_help_message_py(help_text)
            # Exact types, choices and defaults from the parser object itself,
            # when the script can be read this way; the help text otherwise.
            introspected = (
                _HelpMessageParser.introspect_argparse(self.exe)
                if self._is_python_script() else None
            )
            if introspected is not None and introspected[1]:
                print("Options read from the argparse parser object.")
                flag_entries = introspected[1]
        else:
            print("Parsing help message as C/C++ style format.")
            header, flag_entries = _HelpMessageParser.parse_help_message(help_text)

        # Read selected flags and optional overrides from the flags file.
        # Supported formats per non-empty, non-comment line:
        #   - "--flag"                              (backward compatible)
        #   - "--flag,info,default,entry_type"     (CSV-style overrides)
        # Empty fields fall back to values parsed from the help message.
        selected_specs = []
        with open(self.flags_file) as f:
            for raw_line in f:
                line = raw_line.strip()
                if not line or line.startswith("#"):
                    continue

                # If no comma is present, treat as a simple flag name.
                if "," not in line:
                    selected_specs.append({
                        "flag": line,
                        "info": "",
                        "default": "",
                        "entry_type": "",
                    })
                    continue

                parts = line.split(",", 3)
                # Pad missing columns if needed
                while len(parts) < 4:
                    parts.append("")
                flag_txt, info_txt, default_txt, entry_type_txt = parts
                selected_specs.append({
                    "flag": flag_txt.strip(),
                    "info": info_txt.strip(),
                    "default": default_txt.strip(),
                    "entry_type": entry_type_txt.strip(),
                })

        updated_json = self.add_input_gui_json(selected_specs, flag_entries, header)

        with open(self.output_json_path, "w") as f:
            json.dump(updated_json, f, indent=2)

        print(
            f"GUI layout (with input panel details added) saved to {self.output_json_path}"
        )
