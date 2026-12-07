from typing import List, Optional, Tuple, Dict
import json
import re
import shutil
from pathlib import Path
import subprocess
import sys

# Run in a separate interpreter: replace ArgumentParser.parse_args (and
# parse_known_args) so that the first call made by the script dumps the
# parser's options as JSON and stops the script, before it does any work.
_ARGPARSE_BOOTSTRAP = r'''
import argparse, json, runpy, sys

class _Done(BaseException):
    pass

def _value(v):
    if v is None or isinstance(v, (bool, int, float, str)):
        return v
    if isinstance(v, (list, tuple)):
        return [_value(x) for x in v]
    return str(v)

def _dump(parser, *args, **kwargs):
    formatter = parser._get_formatter()
    actions = []
    for act in parser._actions:
        if isinstance(act, (argparse._HelpAction, argparse._VersionAction)):
            continue
        help_text = ''
        if act.help and act.help != argparse.SUPPRESS:
            try:
                help_text = formatter._expand_help(act)
            except Exception:
                help_text = act.help
        actions.append({
            'flags': list(act.option_strings),
            'dest': act.dest,
            'nargs': act.nargs if act.nargs is None or isinstance(act.nargs, int) else str(act.nargs),
            'type': act.type.__name__ if act.type in (int, float) else None,
            'choices': [str(c) for c in act.choices] if act.choices else [],
            'default': None if act.default is argparse.SUPPRESS else _value(act.default),
            'required': bool(act.required),
            'help': help_text,
        })
    print('@@AUTOCLIP-ARGPARSE@@' + json.dumps({'description': parser.description or '', 'actions': actions}))
    sys.stdout.flush()
    raise _Done

argparse.ArgumentParser.parse_args = _dump
argparse.ArgumentParser.parse_known_args = _dump
sys.argv = [sys.argv[1]]
try:
    runpy.run_path(sys.argv[0], run_name='__main__')
except _Done:
    pass
'''

class _HelpMessageParser:
    @staticmethod
    def parse_help_message(help_text: str) -> Tuple[str, List[Dict]]:
        """Parse non-argparse (C/C++-style) help text into a header and flags.

        The parser assumes a free-form header followed by lines that start with
        one or more flags and optional argument placeholders, separated from
        their description by two or more spaces. It also tries to detect default
        values specified via bracket or parenthetical forms like `[=arg(=VAL)]`
        or `(=VAL)`.

        Args:
            help_text: Help message from the CLI tool (e.g., `<exe> --help`).

        Returns:
            A tuple of:
              - header: header text (newlines collapsed to spaces)
              - flag_entries: list of dicts with keys: flags, arg, default, description

        Notes:
            - This parser is best-effort and tailored to typical patterns seen
              in hand-rolled or C/C++ libraries' help outputs.
        """

        lines = help_text.strip().splitlines()
        header_lines = []
        flag_start_idx = None

        for i, line in enumerate(lines):
            if re.match(r"^\s{0,4}-", line):
                flag_start_idx = i
                break
            header_lines.append(line)

        header = "\n".join(header_lines[:-2]).strip()
        flag_entries = []
        current_flag = None
        current_desc = []

        def commit_flag():
            if current_flag:
                description = " ".join(current_desc).strip()
                if description.startswith(":"):  # "-flag value\n   : description"
                    description = description[1:].strip()
                default = current_flag.get("default", None)
                if default is None and current_flag.get("arg"):
                    # "(default: X)" or a trailing "[X]" (MSMS) in the description
                    m = re.search(r"\(default:\s*([^)]+)\)", description, re.IGNORECASE) \
                        or re.search(r"\[([^\[\]]+)\]\s*$", description)
                    if m:
                        default = m.group(1).strip()
                flag_entries.append(
                    {
                        "flags": current_flag.get("flags", []),
                        "arg": current_flag.get("arg", None),
                        "default": default,
                        "description": description,
                    }
                )

        flag_line_re = re.compile(r"^\s{0,4}-")

        for line in lines[flag_start_idx:]:
            if not line.strip():
                continue
            if re.match(r"^\s*\w.*:\s*$", line) and not re.match(r"^\s*-", line):
                continue

            if flag_line_re.match(line):
                commit_flag()
                parts = re.split(r"\s{2,}", line.strip(), maxsplit=1)
                # Other conventions separate the flag from its description
                # with a colon, e.g. "-in none/filename : read input" (LAMMPS)
                # or "-probe_radius float : probe sphere radius" (MSMS).
                if len(parts) == 1 or parts[1].startswith(":"):
                    m_colon = re.match(r"^(-\S.*?)\s*:\s+(.*)$", line.strip())
                    if m_colon:
                        parts = [m_colon.group(1), m_colon.group(2)]
                flag_part = parts[0]
                desc_part = parts[1] if len(parts) > 1 else ""
                # Anchor on a line start or a blank so that a hyphen inside a
                # word is not mistaken for a short flag: without it, the default
                # shown by boost as "(=rrt-star)" yields a spurious "-s" entry.
                # Single-dash flags keep all their characters ("-in", "-no_area").
                flags = re.findall(r"(?:^|\s)(--\w[\w-]*|-[A-Za-z_][\w-]*)", flag_part)
                # Any other token (e.g. "arg", "float", "none/filename") is a
                # value placeholder; boost's "[ --long ]" brackets and "(=default)"
                # are not.
                others = [
                    t for t in flag_part.split()
                    if t not in flags and t not in {"[", "]"} and not t.startswith("(=")
                ]
                arg = "arg" if others else None

                default = None
                m_bracket = re.search(r"\[=arg\(=([^)]+)\)\]", flag_part)
                m_paren = re.search(r"\(=([^)]+)\)", flag_part)
                if m_bracket:
                    default = m_bracket.group(1)
                elif m_paren:
                    default = m_paren.group(1)

                current_flag = {"flags": flags, "arg": arg, "default": default}
                current_desc = [desc_part.strip()] if desc_part else []
            elif current_flag:
                current_desc.append(line.strip())

        commit_flag()
        return header.replace("\n", " "), flag_entries

    @staticmethod
    def introspect_argparse(exe: str, timeout: float = 60) -> Optional[Tuple[str, List[Dict]]]:
        """Read the options of a Python CLI from its argparse parser object.

        The script is run in a separate interpreter until it calls
        ``parse_args()``; the parser then gives each option exactly: flags,
        whether it takes a value, ``type`` (int/float), ``choices``, ``nargs``
        and the default value. Returns ``(description, flag_entries)`` in the
        format of :meth:`parse_help_message_py` (plus ``type`` and ``nargs``),
        or None if the script cannot be read this way; the caller then parses
        the help text. Positional arguments are not returned.
        """
        script = shutil.which(exe) or exe
        # Use the interpreter of the environment the script is installed in
        # (the python next to it in bin/), as when the script runs normally.
        python = Path(script).resolve().parent / "python"
        interpreter = str(python) if python.is_file() else sys.executable
        try:
            result = subprocess.run(
                [interpreter, "-c", _ARGPARSE_BOOTSTRAP, script],
                stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, stdin=subprocess.DEVNULL,
                text=True, timeout=timeout,
            )
        except (OSError, subprocess.SubprocessError):
            return None
        marker = "@@AUTOCLIP-ARGPARSE@@"
        line = next((l for l in result.stdout.splitlines() if l.startswith(marker)), None)
        if line is None:
            return None
        try:
            data = json.loads(line[len(marker):])
        except ValueError:
            return None

        entries: List[Dict] = []
        for act in data.get("actions", []):
            if not act.get("flags"):
                continue  # positional argument
            default = act.get("default")
            if default is None or isinstance(default, bool):
                default_txt = ""
            elif isinstance(default, list):
                default_txt = " ".join(str(v) for v in default)
            else:
                default_txt = str(default)
            entries.append({
                "flags": act["flags"],
                "arg": None if act.get("nargs") == 0 else "value",
                "default": default_txt,
                # one line, as argparse prints it in the help text
                "description": " ".join((act.get("help") or "").split()),
                "choices": act.get("choices") or [],
                "type": act.get("type"),
                "nargs": act.get("nargs"),
            })
        return data.get("description", ""), entries

    @staticmethod
    def looks_like_argparse(help_text: str) -> bool:
        """True for the help of a Python argparse parser, whatever the executable name.

        argparse starts with "usage:" and lists the options under "options:"
        (Python >= 3.10) or "optional arguments:".
        """
        lines = [l for l in help_text.strip().splitlines() if l.strip()]
        return bool(lines) and lines[0].startswith("usage:") and any(
            re.match(r"^(options|optional arguments):\s*$", l) for l in lines
        )

    @staticmethod
    def parse_help_message_py(help_text: str) -> Tuple[str, List[Dict]]:
        """Parse argparse-style help into a header and flags with metadata.

        This supports typical Python `argparse` output: a synopsis and
        description section, followed by an "options:" or "optional arguments:"
        section. For each option line, flags are extracted and a value placeholder
        is detected when present (e.g., `--opt VALUE`, `--opt=<VALUE>`, `[0..2]`,
        `<path>`, etc.). Defaults are parsed from descriptions when shown as
        "(default: VALUE)".

        Args:
            help_text: Help message from the Python CLI tool (e.g., `<script> -h`).

        Returns:
            A tuple of:
              - header: header text (newlines collapsed to spaces)
              - flag_entries: list of dicts with keys: flags, arg, default, description
        """
        lines = help_text.strip().splitlines()
        header_lines = []
        flag_start_idx = None

        # Find where the options section starts
        for i, line in enumerate(lines):
            if re.match(r"^\s*options:\s*$", line, re.IGNORECASE):
                flag_start_idx = i + 1
                break
            elif re.match(r"^\s*optional arguments:\s*$", line, re.IGNORECASE):
                flag_start_idx = i + 1
                break
            else:
                header_lines.append(line)

        # Extract header (everything before options section)
        header = "\n".join(header_lines).strip()
        
        if flag_start_idx is None:
            return header, []

        flag_entries = []
        current_flag = None
        current_desc = []

        def _normalize_default(raw: str) -> str:
            """Normalize default strings for GUI use.

            - "None" (any case) -> "".
            - "[10]" -> "10".
            - "[5, 10, 15]" or "[5,10,   15]" -> "5 10 15".
            - Otherwise, return the stripped value.
            """
            if raw is None:
                return ""

            val = raw.strip()
            if val.lower() == "none":
                return ""

            # Handle bracketed list defaults like [5], [5, 10, 15], [5,10,   15]
            m_list = re.match(r"^\[(.*)\]$", val)
            if m_list:
                inner = m_list.group(1)
                # Split on commas and normalize spaces
                parts = [p.strip() for p in inner.split(",") if p.strip()]
                return " ".join(parts)

            return val

        def commit_flag():
            """Helper to finalize the current flag being processed."""
            if current_flag and current_flag.get("flags"):
                desc_text = " ".join(current_desc).strip()

                default_val = current_flag.get("default", None)
                if default_val is None and desc_text:
                    m = re.search(r"\(default:\s*([^\)]+)\)", desc_text, re.IGNORECASE)
                    if m:
                        default_val = m.group(1).strip()

                # Normalize default representation for GUI
                default_val = _normalize_default(default_val)

                flag_entries.append({
                    "flags": current_flag["flags"],
                    "arg": current_flag.get("arg", None),
                    "default": default_val,
                    "description": desc_text,
                    "choices": current_flag.get("choices") or [],
                })

        # Process lines starting from options section
        for line in lines[flag_start_idx:]:
            stripped = line.strip()
            
            if not stripped:
                continue
                
            if re.match(r"^\s{2,}-", line):
                commit_flag()
                
                parts = re.split(r"\s{2,}", stripped, maxsplit=1)
                flag_part = parts[0]
                desc_part = parts[1] if len(parts) > 1 else ""
                
                flags = re.findall(r"(?:^|\s)(-{1,2}[\w-]+)", flag_part)

                # Determine if this flag takes an argument
                arg = None
                default = None

                value_tok = re.search(
                    r"\s(\{[^}]+\}|\[[^\]]+\]|\([^)]+\)|<[^>]+>|[A-Za-z0-9_.-]+)\s*$",
                    flag_part
                )
                choices = None
                if value_tok:
                    token = value_tok.group(1)
                    # ignore if token is actually another short/long flag
                    if not token.startswith("-"):
                        arg = "value"
                        # argparse renders a "choices" option as "{a,b,c}";
                        # keep the values so the GUI can offer a drop-down list.
                        if token.startswith("{") and token.endswith("}"):
                            choices = [
                                c.strip() for c in token[1:-1].split(",") if c.strip()
                            ]

                # Also accept equals form like --opt=VALUE
                if arg is None and "=" in flag_part and not flag_part.strip().endswith("="):
                    arg = "value"

                # Keep previous default extraction from description
                if desc_part:
                    default_match = re.search(r"\(default:\s*([^)]+)\)", desc_part, re.IGNORECASE)
                    if default_match:
                        default = default_match.group(1).strip()

                current_flag = {
                    "flags": flags,
                    "arg": arg,
                    "default": default,
                    "choices": choices,
                }
                current_desc = [desc_part] if desc_part else []
            elif current_flag:
                current_desc.append(line.strip())

        commit_flag()
        
        return header.replace("\n", " "), flag_entries
