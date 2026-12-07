from __future__ import annotations

import json
import os
import re
import shutil
import subprocess
import warnings
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Tuple

from vmd_to_chimerax import convert_post_dir  # Core/Molecular_viewers: VMD scene -> ChimeraX script


def _convert_cif_to_pdb(cif_path: Path, output_dir: Path) -> Optional[Path]:
    """Convert a CIF file to PDB format for VMD compatibility.
    
    Uses BioPython with auth_residues=True to preserve author residue numbering.
    Returns the path to the converted PDB file, or None if conversion failed.
    """
    pdb_out = output_dir / (cif_path.stem + "_converted.pdb")
    
    try:
        from Bio.PDB import MMCIFParser, PDBIO
        # auth_residues=True ensures we use author residue numbering (matches C++ tool output)
        parser = MMCIFParser(QUIET=True, auth_residues=True, auth_chains=True)
        structure = parser.get_structure("structure", str(cif_path))
        io = PDBIO()
        io.set_structure(structure)
        io.save(str(pdb_out))
        if pdb_out.exists():
            return pdb_out
    except ImportError:
        pass
    except Exception as e:
        warnings.warn(f"Failed to convert CIF to PDB: {e}")
    
    return None


# ---------------------------
# Summary extraction
# ---------------------------
class SummaryWriter:
    """Extract summary blocks from the BIF log and write outputText1.txt.
    """

    LOG_PATTERNS = ("sbl-bif-chainsW-atomic*log.txt",)

    def _find_first(self, root: Path, patterns: Iterable[str]) -> Optional[Path]:
        for pat in patterns:
            for p in root.rglob(pat):
                return p
        return None

    def _extract_block(self, lines: List[str], start_rx: re.Pattern, stop_pred) -> List[str]:
        n = len(lines)
        start_idx = None
        for i, ln in enumerate(lines):
            if start_rx.search(ln):
                start_idx = i
                break
        if start_idx is None:
            return []
        block: List[str] = []
        for j in range(start_idx, n):
            ln = lines[j]
            if stop_pred(ln):
                break
            block.append(ln.rstrip("\n"))
        return block

    def write(self, output_dir: Path, post_dir: Path) -> Path:
        post_dir.mkdir(parents=True, exist_ok=True)
        out_path = post_dir / "outputText1.txt"
        log = self._find_first(output_dir, self.LOG_PATTERNS)
        if not log:
            out_path.write_text("Log file not found. No interface information available.\n", encoding="utf-8")
            return out_path
        try:
            lines = log.read_text(encoding="utf-8", errors="ignore").splitlines(True)
        except Exception as e:
            out_path.write_text(f"Failed to read log file: {e}\n", encoding="utf-8")
            return out_path

        rx_biochem = re.compile(r"^Found\s+.*\s+biochemical interfaces\s*:", re.IGNORECASE)
        rx_binary = re.compile(r"^Found\s+.*\s+binary interfaces", re.IGNORECASE)
        stop_pred = lambda s: s.strip().lower().startswith("report")

        biochem_block = self._extract_block(lines, rx_biochem, stop_pred)
        binary_block = self._extract_block(lines, rx_binary, stop_pred)

        out_lines: List[str] = []
        if biochem_block or binary_block:
            out_lines.append("Extracted Log Sections")
            out_lines.append("----------------------")
        if biochem_block:
            out_lines.append("Biochemical Interfaces")
            out_lines.append("----------------------")
            out_lines.extend(biochem_block)
            out_lines.append("")
        if binary_block:
            out_lines.append("Binary Interfaces")
            out_lines.append("-----------------")
            out_lines.extend(binary_block)
        if not out_lines:
            out_lines.append("No biochemical or binary interface sections found in log file.")
        out_path.write_text("\n".join(out_lines) + "\n", encoding="utf-8")
        return out_path


# ---------------------------
# Render DOT -> PDF and write titles
# ---------------------------
@dataclass
class PDFResult:
    created: Dict[str, str]  # filename -> title


class PDFBuilder:
    VOR_DOT_PATTERNS = ("sbl-bif-chainsW-atomic*vor_interfaces_graph.dot",)
    BIOCHEM_DOT_PATTERNS = ("sbl-bif-chainsW-atomic*biochemical_interfaces_graph.dot",)

    def _find_first(self, root: Path, patterns: Iterable[str]) -> Optional[Path]:
        for pat in patterns:
            for p in root.rglob(pat):
                return p
        return None

    def _render_dot(self, dot_file: Path, pdf_out: Path) -> Tuple[bool, str]:
        dot_exe = shutil.which("dot")
        if not dot_exe:
            return False, "Graphviz 'dot' not found in PATH"
        try:
            proc = subprocess.run([dot_exe, "-Tpdf", str(dot_file), "-o", str(pdf_out)],
                                  capture_output=True, text=True)
        except Exception as e:
            return False, f"Failed to run dot: {e}"
        if proc.returncode != 0:
            return False, proc.stderr.strip() or "dot returned non-zero exit code"
        return True, f"Rendered {pdf_out.name}"

    def render(self, output_dir: Path, post_dir: Path) -> PDFResult:
        post_dir.mkdir(parents=True, exist_ok=True)
        created: Dict[str, str] = {}
        vor_dot = self._find_first(output_dir, self.VOR_DOT_PATTERNS)
        bio_dot = self._find_first(output_dir, self.BIOCHEM_DOT_PATTERNS)

        if vor_dot:
            out1 = post_dir / "outputPDF1.pdf"
            ok, _ = self._render_dot(vor_dot, out1)
            if ok:
                created[out1.name] = "VOR/binary interfaces"
        if bio_dot:
            out2 = post_dir / "outputPDF2.pdf"
            ok, _ = self._render_dot(bio_dot, out2)
            if ok:
                created[out2.name] = "Biochemical interfaces"

        # Titles mapping file for GUI
        if created:
            titles_path = post_dir / "pdftitles.txt"
            titles_path.write_text("\n".join(f"{k}: {v}" for k, v in created.items()) + "\n", encoding="utf-8")
        return PDFResult(created=created)


# ---------------------------
# PDB detection in logs
# ---------------------------
class PDBLocator:
    LOG_PATTERNS = ("sbl-bif-chainsW-atomic*log.txt",)

    def _find_first(self, root: Path, patterns: Iterable[str]) -> Optional[Path]:
        for pat in patterns:
            for p in root.rglob(pat):
                return p
        return None

    def find(self, output_dir: Path) -> Optional[str]:
        """Extract the input PDB path from the BIF log.

        Searches the first few lines for a command invocation containing
        -f/--filename and resolves the path, preferring absolute then
        relative to the log's directory.
        """
        log_path = self._find_first(output_dir, self.LOG_PATTERNS)
        if not log_path:
            return None
        try:
            content = log_path.read_text(encoding="utf-8", errors="ignore")
            lines = content.splitlines()
            for line in lines[:10]:
                s = line.strip()
                if "sbl-bif" in s and ("-f" in s or "--filename" in s):
                    import shlex
                    try:
                        tokens = shlex.split(s)
                    except Exception:
                        tokens = s.split()
                    for i, tok in enumerate(tokens):
                        if tok in ("-f", "--filename") and i + 1 < len(tokens):
                            pdb_path = tokens[i + 1]
                            p = Path(pdb_path)
                            if p.exists():
                                return str(p)
                            rel = (log_path.parent / pdb_path).resolve()
                            if rel.exists():
                                return str(rel)
        except Exception:
            pass
        return None


# ---------------------------
# Viewer builders
# ---------------------------
class VMDBuilder:
    VMD_PATTERNS = (
        "sbl-bif-chainsW-atomic*vor_interfaces_graph.vmd",
        "sbl-bif-chainsW-atomic*biochemical_interfaces_graph.vmd",
    )

    def _find_all(self, root: Path, patterns: Iterable[str]) -> List[Path]:
        out: List[Path] = []
        for pat in patterns:
            out.extend(root.rglob(pat))
        # Sort VOR first for stable ordering
        def sort_key(p: Path):
            return (0 if 'vor_interfaces_graph' in p.name else 1, p.name)
        return sorted(out, key=sort_key)

    def create(self, output_dir: Path, post_dir: Path, pdb_file: str) -> Path:
        out = post_dir / "1.vmd"
        files = self._find_all(output_dir, self.VMD_PATTERNS)
        
        # Handle CIF files - VMD doesn't support CIF well, convert to PDB
        pdb_path = Path(pdb_file)
        ext = pdb_path.suffix.lower()
        structure_file = pdb_file
        
        if ext in ('.cif', '.mmcif'):
            # Convert CIF to PDB for VMD compatibility
            converted = _convert_cif_to_pdb(pdb_path, post_dir)
            if converted:
                structure_file = str(converted)
        
        header = [
            "# Load protein structure\n",
            f"mol new {structure_file}\n",
            "mol modselect 0 top protein\n",
            "mol modstyle 0 top NewCartoon 0.300000 10.000000 4.100000 0\n",
            "mol modmaterial 0 top Transparent\n",
            "mol modcolor 0 top Chain\n",
            "mol off top\n",
            "color Display Background white\n",
            "display projection orthographic\n",
            "axes location off\n",
            "\n# Interface visualizations\n",
        ]
        merged: List[str] = []
        for p in files:
            try:
                merged.append(f"# ---- Begin from {p.name} ----\n")
                merged.extend(p.read_text(encoding="utf-8", errors="ignore").splitlines(True))
                merged.append(f"# ---- End from {p.name} ----\n\n")
            except Exception:
                continue

        # Find all `mol modstyle 0 top NewRibbons` lines and add `mol off top` after each.
        rx_newribbons = re.compile(r"^\s*mol\s+modstyle\s+0\s+top\s+NewRibbons\b", re.IGNORECASE)
        processed: List[str] = []
        for line in merged:
            processed.append(line)
            if rx_newribbons.search(line):
                processed.append("mol off top\n")
        tail = ["\n# Final view\n", "display resetview\n"]
        out.write_text("".join(header + processed + tail), encoding="utf-8")
        return out


class PyMOLBuilder:
    PYMOL_PATTERNS = (
        "sbl-bif-chainsW-atomic*vor_interfaces_graph.py",
        "sbl-bif-chainsW-atomic*biochemical_interfaces_graph.py",
    )

    def _find_all(self, root: Path, patterns: Iterable[str]) -> List[Path]:
        out: List[Path] = []
        for pat in patterns:
            out.extend(root.rglob(pat))
        def sort_key(p: Path):
            return (0 if 'vor_interfaces_graph' in p.name else 1, p.name)
        return sorted(out, key=sort_key)

    def create(self, output_dir: Path, post_dir: Path, pdb_file: str) -> Path:
        out = post_dir / "1.py"
        py_files = self._find_all(output_dir, self.PYMOL_PATTERNS)
        if not py_files:
            script = (
                "from pymol import cmd\n"
                "from pymol import util\n"
                "cmd.reinitialize()\n"
                f"cmd.load('{pdb_file}')\n"
                "cmd.show('cartoon')\n"
                "util.cbc('all')\n"
                "cmd.hide('everything', 'all')\n"
                "cmd.bg_color('white')\n"
            )
            out.write_text(script, encoding="utf-8")
            return out
        header_lines_to_skip = 5
        inserted_setup = [
            "# ---- Post script inserted viewer setup ----\n",
            "from pymol import util\n",
            "_sbl_structure_obj = 'sbl_structure'\n",
            f"cmd.load('{pdb_file}', _sbl_structure_obj)\n",
            "util.cbc('all')\n",
            "cmd.bg_color('white')\n",
            "cmd.hide('everything', 'all')\n",
            "_sbl_chains = cmd.get_chains(_sbl_structure_obj)\n",
            "for _ch in _sbl_chains:\n",
            "    _safe = ''.join((c if c.isalnum() else '_') for c in str(_ch))\n",
            "    _obj = f'mol_chain_{_safe}'\n",
            "    cmd.create(_obj, f'{_sbl_structure_obj} and chain {_ch}')\n",
            "    cmd.show('cartoon', _obj)\n",
            "    cmd.disable(_obj)\n",
            "cmd.delete(_sbl_structure_obj)\n",
            "# ---- Post script inserted viewer setup ----\n",
        ]

        # The generated VOR scripts include per-chain selection/rendering blocks after the first
        # "# Set up optimal molecular view" section. We want chain visibility controlled via the
        # per-chain objects (mol_chain_*) we create in `inserted_setup`, so strip everything from
        # the first occurrence of that marker to the end of the imported VOR script.
        opt_view_marker = "# Set up optimal molecular view"
        combined: List[str] = []
        for idx, py in enumerate(py_files):
            try:
                lines = py.read_text(encoding="utf-8", errors="ignore").splitlines(True)
            except Exception:
                continue

            if idx == 0:
                first_marker_idx: Optional[int] = None
                for i, ln in enumerate(lines):
                    if opt_view_marker in ln:
                        first_marker_idx = i
                        break
                if first_marker_idx is not None:
                    lines = lines[:first_marker_idx]

            combined.append(f"# ---- Begin from {py.name}{' (skipping header)' if idx>0 else ''} ----\n")
            if idx == 0:
                insert_at = min(header_lines_to_skip, len(lines))
                combined.extend(lines[:insert_at])
                combined.extend(inserted_setup)
                combined.extend(lines[insert_at:])
            else:
                combined.extend(lines[header_lines_to_skip:] if len(lines) > header_lines_to_skip else [])
            combined.append(f"# ---- End from {py.name} ----\n\n")
        out.write_text("".join(combined), encoding="utf-8")
        return out


class ChimeraXBuilder:
    """Write post/1_chimerax.py from post/1.vmd: the ChimeraX plugin shows the scene of the VMD plugin: the VMD script is written as for the VMD
    viewer, then converted (see vmd_to_chimerax; each VMD molecule becomes a ChimeraX model).

    The executable runs with VMD viewer flags, as for the VMD plugin. Open the result in ChimeraX
    with: open 1_chimerax.py
    """

    def create(self, output_dir: Path, post_dir: Path, pdb_file: str) -> Optional[Path]:
        VMDBuilder().create(output_dir, post_dir, pdb_file)
        return convert_post_dir(post_dir)


class NGLBuilder:
    VMD_PATTERNS = (
        "sbl-bif-chainsW-atomic*vor_interfaces_graph.vmd",
        "sbl-bif-chainsW-atomic*biochemical_interfaces_graph.vmd",
    )

    def _find_all(self, root: Path, patterns: Iterable[str]) -> List[Path]:
        out: List[Path] = []
        for pat in patterns:
            out.extend(root.rglob(pat))
        def sort_key(p: Path):
            return (0 if 'vor_interfaces_graph' in p.name else 1, p.name)
        return sorted(out, key=sort_key)

    def _collect_chains_from_vmd(self, files: List[Path]) -> List[str]:
        """Parse VMD scripts to collect chain identifiers.

        We look for lines like: mol modselect 0 top "chain A"
        or without quotes:      mol modselect 0 top chain A
        and extract the single-letter/alphanumeric chain ID.
        """
        chains = set()
        # Accept optional quotes around the selection, single alnum chain ID
        rx = re.compile(r"mol\s+modselect\s+\d+\s+top\s+\"?chain\s+([A-Za-z0-9])\"?",
                        re.IGNORECASE)
        for p in files:
            try:
                for line in p.read_text(encoding="utf-8", errors="ignore").splitlines():
                    m = rx.search(line)
                    if m:
                        chains.add(m.group(1).upper())
            except Exception:
                continue
        return sorted(chains)

    def _parse_vmd_files(self, files: List[Path]) -> Tuple[List[Dict[str, object]], List[Dict[str, object]]]:
        """Parse cylinders and text labels from VMD scripts.

        Supports both 'graphics top cylinder' and 'draw text' syntaxes, and
        also handles 'graphics top text' as a fallback. Cylinder radius is
        scaled by 3.0 and colored red to match previous behavior.
        """
        cylinders: List[Dict[str, object]] = []
        texts: List[Dict[str, object]] = []
        cyl_re = re.compile(r"graphics\s+top\scylinder\s+\{([^}]+)\}\s+\{([^}]+)\}\s+radius\s+([0-9.]+)")
        txt_re = re.compile(r"graphics\s+top\stext\s+\{([^}]+)\}\s+(.*)")
        for p in files:
            try:
                for raw in p.read_text(encoding="utf-8", errors="ignore").splitlines():
                    line = raw.strip()
                    # Preferred split-based parsing (robust for our exporters)
                    if line.startswith("graphics top cylinder"):
                        fields = line.split()
                        if len(fields) >= 11:
                            try:
                                start = [float(fields[3].strip("{}")), float(fields[4]), float(fields[5].strip("}"))]
                                end = [float(fields[6].strip("{}")), float(fields[7]), float(fields[8].strip("}"))]
                                radius = float(fields[10]) * 3.0  # scale radius to match previous behavior
                                cylinders.append({
                                    "start": start,
                                    "end": end,
                                    "radius": radius,
                                    "color": [1.0, 0.0, 0.0],  # red
                                })
                            except Exception:
                                pass
                        continue
                    if line.startswith("draw text"):
                        fields = line.split()
                        if len(fields) >= 5:
                            try:
                                position = [float(fields[2].strip("{}")), float(fields[3]), float(fields[4].strip("}"))]
                                text = " ".join(fields[5:]).strip('"')
                                texts.append({"position": position, "text": text})
                            except Exception:
                                pass
                        continue
                    # Fallback regex-based parsing for other generators
                    m = cyl_re.search(line)
                    if m:
                        try:
                            p1 = [float(x) for x in m.group(1).split()]
                            p2 = [float(x) for x in m.group(2).split()]
                            radius = float(m.group(3)) * 3.0
                            if len(p1) == 3 and len(p2) == 3:
                                cylinders.append({"start": p1, "end": p2, "radius": radius, "color": [1.0, 0.0, 0.0]})
                        except Exception:
                            pass
                        continue
                    m2 = txt_re.search(line)
                    if m2:
                        try:
                            pos = [float(x) for x in m2.group(1).split()]
                            text = m2.group(2).strip().strip('"')
                            if len(pos) == 3 and text:
                                texts.append({"position": pos, "text": text})
                        except Exception:
                            pass
            except Exception:
                continue
        return cylinders, texts

    def create(self, output_dir: Path, post_dir: Path, pdb_file: str) -> Path:
        post_dir.mkdir(parents=True, exist_ok=True)
        pdb_basename = os.path.basename(pdb_file)
        # Copy PDB into post directory as structure_1.pdb (matches old behavior)
        pdb_src = Path(pdb_file)
        pdb_dst = post_dir / pdb_basename
        try:
            if pdb_src.exists() and pdb_src.resolve() != pdb_dst.resolve():
                shutil.copyfile(pdb_src, pdb_dst)
        except Exception:
            pass
        vmd_files = self._find_all(output_dir, self.VMD_PATTERNS)
        cylinders: List[Dict[str, object]] = []
        texts: List[Dict[str, object]] = []
        chain_ids: List[str] = []
        if vmd_files:
            cyl, txt = self._parse_vmd_files(vmd_files)
            cylinders.extend(cyl)
            texts.extend(txt)
            chain_ids = self._collect_chains_from_vmd(vmd_files)
        json_data: Dict[str, object] = {
            "structures": [
                {
                    "file": pdb_basename,
                    "rep": "cartoon",
                    "selection": "protein",
                    "opacity": 0.5,
                    "visible": False,
                }
            ],
            # Hint the viewer to hide base structure and use chain selections by default
            "preferences": { "chainsVisibleByDefault": True },
        }
        if cylinders:
            json_data["cylinders"] = cylinders
        if texts:
            json_data["texts"] = texts
        if chain_ids:
            # Build selections for each discovered chain with rep/opacity
            selections: List[Dict[str, object]] = []
            for ch in chain_ids:
                selections.append({
                    "name": f"Chain {ch}",
                    "selection": f":{ch}",
                    "rep": "cartoon",
                    "opacity": 0.5,
                    "visible": False,
                })
            json_data["selections"] = selections
        out = post_dir / "1.json"
        out.write_text(json.dumps(json_data, indent=2), encoding="utf-8")
        return out
