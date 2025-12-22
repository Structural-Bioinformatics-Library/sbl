from typing import List, Tuple, Dict
import re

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
                flag_entries.append(
                    {
                        "flags": current_flag.get("flags", []),
                        "arg": current_flag.get("arg", None),
                        "default": current_flag.get("default", None),
                        "description": " ".join(current_desc).strip(),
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
                flag_part = parts[0]
                desc_part = parts[1] if len(parts) > 1 else ""
                flags = re.findall(r"(--\w[\w-]*|-\w)", flag_part)
                arg = (
                    "arg"
                    if re.search(r"\barg\b", flag_part) or "[=arg" in flag_part
                    else None
                )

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
                if value_tok:
                    token = value_tok.group(1)
                    # ignore if token is actually another short/long flag
                    if not token.startswith("-"):
                        arg = "value"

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
                    "default": default
                }
                current_desc = [desc_part] if desc_part else []
            elif current_flag:
                current_desc.append(line.strip())

        commit_flag()
        
        return header.replace("\n", " "), flag_entries
