#!/usr/bin/env python3
"""Services module for Spectraldom post-analysis.

Contains SpectraldomPostAnalyzer with the full implementation for discovering
outputs, parsing logs, and generating viewer assets. The CLI runner should
import and delegate to this class.
"""

import json
import re
import shutil
import sys
import warnings
from datetime import datetime
from pathlib import Path
from typing import Dict, List, Optional, Tuple

from vmd_to_chimerax import convert_post_dir  # Core/Molecular_viewers: VMD scene -> ChimeraX script


def _convert_cif_to_pdb(cif_path: Path, pdb_path: Path) -> bool:
    """Convert a CIF/mmCIF file to PDB format using BioPython.

    Uses auth_residues=True and auth_chains=True to preserve author
    residue numbering, which is required for correct atom selection
    in VMD (matching the residue IDs from SBL tools).

    Parameters
    ----------
    cif_path : Path
        Input CIF file path.
    pdb_path : Path
        Output PDB file path.

    Returns
    -------
    bool
        True if conversion succeeded, False otherwise.
    """
    try:
        from Bio.PDB import PDBIO
        from Bio.PDB.MMCIFParser import MMCIFParser

        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            parser = MMCIFParser(QUIET=True, auth_residues=True, auth_chains=True)
            structure = parser.get_structure("structure", str(cif_path))
            io = PDBIO()
            io.set_structure(structure)
            io.save(str(pdb_path))
        return True
    except Exception as e:
        print(f"Failed to convert CIF to PDB: {e}", file=sys.stderr)
        return False


class SpectraldomPostAnalyzer:
    """Locate spectraldom outputs, copy the plot, and emit GUI-compatible text.

    Responsibilities
    ----------------
    - Discover the quality score plot PDF and copy it to ``outputPDF1.pdf``.
    - Parse the log to extract local maxima (k-values) into ``local_maxima.txt``.
    - Optionally prepare viewer assets for VMD, PyMOL, NGL, or ChimeraX.

    Attributes
    ----------
    output_dir : Path
        Root directory to search for spectraldom outputs.
    post_dir : Path
        Destination directory for generated artifacts.
    pdf_path : Path
        Path to ``outputPDF1.pdf``.
    maxima_path : Path
        Path to ``local_maxima.txt``.
    titles_path : Path
        Path to ``pdftitles.txt``.
    k_value_cli : int | None
        Optional k-value provided by CLI that overrides automatic selection.
    viewer : str | None
        Optional viewer type: ``vmd``, ``pymol``, ``ngl``, or ``chimerax``.
    selected_k : int | None
        Final chosen k-value after parsing the log and applying the CLI override.
    """

    QUALITY_PLOT_PATTERNS = ("*quality-score-plot.pdf",)
    LOG_PATTERNS = ("output.log",)

    def __init__(self, output_dir: Path, post_dir: Path, k_value: Optional[int] = None, viewer: Optional[str] = None) -> None:
        self.output_dir = output_dir
        self.post_dir = post_dir
        self.post_dir.mkdir(parents=True, exist_ok=True)

        self.pdf_path = self.post_dir / "outputPDF1.pdf"
        self.maxima_path = self.post_dir / "local_maxima.txt"
        self.titles_path = self.post_dir / "pdftitles.txt"

        self.k_value_cli = k_value  # user requested k (may be None)
        self.viewer = viewer.lower() if viewer else None
        self.selected_k: Optional[int] = None
        self.kmax_shading: Optional[int] = None

    # ---------------------------
    # Helpers
    # ---------------------------
    def _find_first_by_patterns(self, patterns: Tuple[str, ...]) -> Optional[Path]:
        for pattern in patterns:
            for p in self.output_dir.rglob(pattern):
                if p.is_file():
                    return p
        return None

    def _copy_quality_plot(self) -> Tuple[bool, str]:
        quality_plot = self._find_first_by_patterns(self.QUALITY_PLOT_PATTERNS)
        if not quality_plot:
            return False, "Quality score plot PDF not found (pattern: *quality-score-plot.pdf)"
        try:
            shutil.copy2(quality_plot, self.pdf_path)
            return True, f"Copied {quality_plot.name} -> {self.pdf_path.name}"
        except Exception as e:
            return False, f"Failed to copy quality plot: {e}"

    # ---------------------------
    # Viewer helpers
    # ---------------------------
    def _enumerate_vmd_scripts(self) -> List[Path]:
        scripts: List[Path] = []
        try:
            for p in self.output_dir.rglob("*.vmd"):
                if re.search(r"k\d+\.vmd$", p.name):
                    scripts.append(p)
        except Exception:
            return []
        return sorted(scripts, key=lambda x: x.name)

    def _select_k_value(self, maxima_list: List[str]) -> Optional[int]:
        if self.k_value_cli is not None:
            return self.k_value_cli
        if maxima_list:
            # Filter by kmax_shading: pick the best k (first in score-ordered list)
            # that is smaller than kmax_shading to avoid over-segmentation
            for k_str in maxima_list:
                try:
                    k = int(k_str)
                except Exception:
                    continue
                if self.kmax_shading is None or k < self.kmax_shading:
                    return k
            # If all candidates larger than or equal to kmax_shading, fall back to kmax_shading itself
            if self.kmax_shading is not None:
                return self.kmax_shading
        return None

    def _write_pdf_titles(self) -> None:
        title = "Quality Score Plot"
        if self.selected_k is not None:
            title = f"{title} (k={self.selected_k})"
        try:
            with open(self.titles_path, "w", encoding="utf-8") as f:
                f.write(f"{self.pdf_path.name}: {title}\n")
        except Exception as e:
            print(f"Failed to write PDF titles: {e}", file=sys.stderr)

    def _convert_vmd_to_pymol_selection(self, vmd_sel: str) -> str:
        pymol_sel = vmd_sel.replace("resid", "resi")
        import re as _re
        def replace_resi_list(match):
            numbers = match.group(1).strip().split()
            return f"resi {'+'.join(numbers)}"
        pymol_sel = _re.sub(r'resi\s+((?:\d+\s*)+)', replace_resi_list, pymol_sel)
        return pymol_sel

    def _convert_vmd_to_ngl_selection(self, vmd_sel: str) -> str:
        import re as _re
        ngl_sel = vmd_sel
        ngl_sel = _re.sub(r'\bchain\s+([A-Za-z0-9]+)', r':\1', ngl_sel)
        def replace_resid_with_parens(match):
            numbers = match.group(1).strip().split()
            return f"({' or '.join(numbers)})"
        ngl_sel = _re.sub(r'\(\s*resid\s+((?:\d+\s*)+)\s*\)', replace_resid_with_parens, ngl_sel)
        def replace_standalone_resid(match):
            numbers = match.group(1).strip().split()
            return f"({' or '.join(numbers)})"
        ngl_sel = _re.sub(r'\bresid\s+((?:\d+\s*)+)(?!\s*\))', replace_standalone_resid, ngl_sel)
        ngl_sel = _re.sub(r'\bresid\b', '', ngl_sel)
        ngl_sel = _re.sub(r'\s+', ' ', ngl_sel).strip()
        return ngl_sel

    # ---- VMD ----
    def _prepare_vmd_visualization(self) -> Tuple[bool, str]:
        if self.selected_k is None:
            return False, "No k-value selected; skipping VMD visualization"
        scripts = [p for p in self._enumerate_vmd_scripts() if re.search(fr"k{self.selected_k}\.vmd$", p.name)]
        if not scripts:
            return False, f"No VMD scripts found for k={self.selected_k}"
        dest_wrapper = self.post_dir / "1.vmd"
        mol_new_pattern = re.compile(r'mol\s+new\s+([^\s]+)')
        try:
            lines: List[str] = []
            lines.append("# Auto-generated spectraldom VMD visualization wrapper\n")
            lines.append(f"# Timestamp: {datetime.now().isoformat()}\n\n")
            lines.append("# Clean molecules\n")
            lines.append("foreach mid [molinfo list] { mol delete $mid }\n\n")
            for sp in scripts:
                local_copy = self.post_dir / sp.name
                try:
                    if sp.resolve() != local_copy.resolve():
                        # Read the VMD script content
                        script_content = sp.read_text(encoding="utf-8", errors="ignore")
                        
                        # Check if the script references a structure file
                        mol_match = mol_new_pattern.search(script_content)
                        if mol_match:
                            struct_file = mol_match.group(1)
                            struct_path = Path(struct_file)
                            
                            # Try to resolve the structure file path
                            # Check multiple locations: absolute, relative to script, relative to output_dir
                            resolved_struct: Optional[Path] = None
                            if struct_path.is_absolute() and struct_path.exists():
                                resolved_struct = struct_path
                            elif (sp.parent / struct_file).exists():
                                resolved_struct = sp.parent / struct_file
                            elif (self.output_dir / struct_file).exists():
                                resolved_struct = self.output_dir / struct_file
                            elif struct_path.exists():
                                resolved_struct = struct_path
                            
                            if resolved_struct is not None:
                                if resolved_struct.suffix.lower() in (".cif", ".mmcif"):
                                    # Convert CIF to PDB
                                    pdb_name = resolved_struct.stem + ".pdb"
                                    local_pdb = self.post_dir / pdb_name
                                    if _convert_cif_to_pdb(resolved_struct, local_pdb):
                                        # Replace CIF reference with absolute PDB path in the script
                                        script_content = script_content.replace(struct_file, str(local_pdb))
                                    else:
                                        print(f"Warning: Failed to convert {resolved_struct.name} to PDB", file=sys.stderr)
                                else:
                                    # Copy PDB file to post_dir
                                    local_struct = self.post_dir / resolved_struct.name
                                    if resolved_struct.resolve() != local_struct.resolve():
                                        shutil.copy2(resolved_struct, local_struct)
                                    # Update script to use absolute path
                                    script_content = script_content.replace(struct_file, str(local_struct))
                            else:
                                print(f"Warning: Structure file not found: {struct_file}", file=sys.stderr)
                        
                        # Write the (possibly modified) script
                        with open(local_copy, "w", encoding="utf-8") as f:
                            f.write(script_content)
                except Exception:
                    pass
                lines.append(f"# Source {sp.name}\n")
                lines.append(f"if {{[file exists {{{sp.name}}}]}} {{\n    puts \"INFO: Sourcing {sp.name}\"\n    source {{{sp.name}}}\n}}\n\n")
            lines.append("display resetview\n")
            lines.append("display projection orthographic\n")
            lines.append("color Display Background white\n")
            lines.append("axes location off\n")
            with open(dest_wrapper, "w", encoding="utf-8") as f:
                f.writelines(lines)
            return True, f"VMD visualization created: {dest_wrapper.name} (k={self.selected_k})"
        except Exception as e:
            return False, f"Failed to create VMD visualization: {e}"

    # ---- PyMOL ----
    def _prepare_pymol_visualization(self) -> Tuple[bool, str]:
        if self.selected_k is None:
            return False, "No k-value selected; skipping PyMOL visualization"

        pdb_file: Optional[str] = None
        selections: Dict[str, str] = {}
        mol_new_pattern = re.compile(r'mol\s+new\s+([^\s]+)')
        mol_selection_pattern = re.compile(r'mol\s+selection\s+\{([^}]+)\}')
        try:
            for sp in self._enumerate_vmd_scripts():
                if not re.search(fr"k{self.selected_k}\.vmd$", sp.name):
                    continue
                try:
                    txt = sp.read_text(encoding="utf-8", errors="ignore")
                except Exception:
                    continue
                mol_match = mol_new_pattern.search(txt)
                if mol_match and pdb_file is None:
                    pdb_file = mol_match.group(1)
                idx = 1
                for m in mol_selection_pattern.finditer(txt):
                    sel = m.group(1).strip()
                    pymol_sel = self._convert_vmd_to_pymol_selection(sel)
                    selections[f"dom{idx}"] = pymol_sel
                    idx += 1
        except Exception:
            pass
        if pdb_file is None:
            return False, "No PDB file found in VMD script; skipping PyMOL visualization"
        if not selections:
            selections["dom1"] = "all"

        py_path = self.post_dir / "1.py"
        try:
            lines: List[str] = []
            add = lines.append
            add("from pymol import cmd\n")
            add("cmd.reinitialize()\n")
            add(f"cmd.load('{pdb_file}', 'structure')\n")
            add("cmd.hide('everything', 'structure')\n")
            add("cmd.show('cartoon', 'structure')\n")
            colors = ["red","blue","green","yellow","magenta","cyan","orange","violet","salmon","deepteal"]
            ci = 0
            for name, sel in selections.items():
                obj = f"{name}_k{self.selected_k}"
                add(f"cmd.create('{obj}', 'structure and ({sel})')\n")
                add(f"cmd.color('{colors[ci % len(colors)]}', '{obj}')\n")
                ci += 1
            add("cmd.hide('everything', 'structure')\n")
            add("cmd.orient()\n")
            add("cmd.bg_color('white')\n")
            with open(py_path, "w", encoding="utf-8") as f:
                f.writelines(lines)
            return True, f"PyMOL visualization created: {py_path.name} (k={self.selected_k}, selections={len(selections)})"
        except Exception as e:
            return False, f"Failed to create PyMOL visualization: {e}"

    # ---- ChimeraX ----
    def _prepare_chimerax_visualization(self) -> Tuple[bool, str]:
        """Write post/1_chimerax.py from the VMD scripts: the ChimeraX plugin shows the scene of the VMD plugin: the VMD script is written as for the VMD
        viewer, then converted (see vmd_to_chimerax; each VMD molecule becomes a ChimeraX model).
        Open it in ChimeraX with: open 1_chimerax.py
        """
        ok, msg = self._prepare_vmd_visualization()
        if not ok:
            return ok, msg
        out = convert_post_dir(self.post_dir)
        return (True, f"ChimeraX script written: {out.name}") if out else (False, "No VMD script to convert for ChimeraX")
    def _prepare_ngl_visualization(self) -> Tuple[bool, str]:
        """Prepare newest-viewer 1.json from the selected-k VMD script.

        Files written: only ``1.json`` (no other json files, no graphics object).
        """
        if self.selected_k is None:
            return False, "No k-value selected; skipping NGL visualization"

        pdb_file: Optional[str] = None
        selections: Dict[str, str] = {}
        mol_new_pattern = re.compile(r'mol\s+new\s+([^\s]+)')
        mol_selection_pattern = re.compile(r'mol\s+selection\s+\{([^}]+)\}')
        try:
            for sp in self._enumerate_vmd_scripts():
                if not re.search(fr"k{self.selected_k}\.vmd$", sp.name):
                    continue
                try:
                    txt = sp.read_text(encoding="utf-8", errors="ignore")
                except Exception:
                    continue
                mol_match = mol_new_pattern.search(txt)
                if mol_match and pdb_file is None:
                    pdb_file = mol_match.group(1)
                idx = 1
                for m in mol_selection_pattern.finditer(txt):
                    sel = m.group(1).strip()
                    ngl_sel = self._convert_vmd_to_ngl_selection(sel)
                    selections[f"dom{idx}"] = ngl_sel
                    idx += 1
        except Exception:
            pass

        if pdb_file is None:
            return False, "No PDB file found in VMD script; skipping NGL visualization"
        if not selections:
            selections["dom1"] = "all"

        # Copy structure into post_dir (convert CIF to PDB if needed)
        pdb_path = Path(pdb_file)
        # Determine output filename - always use .pdb extension
        if pdb_path.suffix.lower() in (".cif", ".mmcif"):
            local_pdb = self.post_dir / (pdb_path.stem + ".pdb")
        else:
            local_pdb = self.post_dir / pdb_path.name
        try:
            if pdb_path.exists() and pdb_path.resolve() != local_pdb.resolve():
                if pdb_path.suffix.lower() in (".cif", ".mmcif"):
                    # Convert CIF to PDB for viewer compatibility
                    if not _convert_cif_to_pdb(pdb_path, local_pdb):
                        print(f"Warning: Failed to convert {pdb_path.name} to PDB", file=sys.stderr)
                else:
                    shutil.copy2(pdb_path, local_pdb)
        except Exception:
            pass

        try:
            # Remove legacy json assets; keep only 1.json
            for legacy in ("structures.json", "selections.json", "graphics.json"):
                lp = self.post_dir / legacy
                try:
                    if lp.exists():
                        lp.unlink()
                except Exception:
                    pass

            # Build newest viewer schema for 1.json (no graphics section)
            import re as _re
            name_lower = local_pdb.name.lower()
            matches = _re.findall(r"([0-9][a-z0-9]{3})(?=[^a-z0-9]|$)", name_lower)
            pdbid = matches[-1].upper() if matches else _re.sub(r"[^A-Za-z0-9]", "", local_pdb.stem).upper() or local_pdb.stem
            pdbid = _re.sub(r"^TMP_?", "", pdbid, flags=_re.IGNORECASE)

            structures_desc = [{
                "name": pdbid,
                "file": local_pdb.name,
                "rep": "cartoon",
                "selection": "protein",
                "opacity": 0.5,
                "visible": False
            }]

            sel_array = []
            dom_index_re = _re.compile(r"dom(\d+)", _re.IGNORECASE)
            for dom_key, ngl_sel in selections.items():
                m = dom_index_re.match(dom_key)
                idx = m.group(1) if m else None
                sel_name = f"{pdbid}_DOM_{idx}" if idx else f"{pdbid}_DOM"
                if self.selected_k is not None:
                    sel_name = f"{sel_name}_k{self.selected_k}"
                sel_array.append({
                    "name": sel_name,
                    "structure": pdbid,
                    "selection": ngl_sel,
                    "rep": "cartoon",
                    "opacity": 0.8
                })

            combined = {
                "structures": structures_desc,
                "selections": sel_array,
                "preferences": {"chainsVisibleByDefault": False}
            }
            with open(self.post_dir / "1.json", "w", encoding="utf-8") as f:
                json.dump(combined, f, indent=2)

            return True, f"NGL visualization assets created (k={self.selected_k})"
        except Exception as e:
            return False, f"Failed to create NGL visualization: {e}"

    # ---------------------------
    # Log parsing
    # ---------------------------
    def _parse_kmax_shading(self) -> Tuple[bool, str]:
        """Parse kmax_shading from the log line:
        'kmax-shading to avoid over-segmentation <value>'
        """
        log_path = self._find_first_by_patterns(self.LOG_PATTERNS)
        if not log_path:
            return False, "Log file (output.log) not found for kmax_shading"
        try:
            with open(log_path, "r", encoding="utf-8", errors="ignore") as f:
                content = f.read()
        except Exception as e:
            return False, f"Failed to read log file for kmax_shading: {e}"

        match = re.search(r"kmax-shading to avoid over-segmentation\s+(\d+)", content)
        if not match:
            return False, "kmax-shading value not found in log file"
        self.kmax_shading = int(match.group(1))
        return True, f"Parsed kmax_shading={self.kmax_shading}"

    def _parse_local_maxima(self) -> Tuple[bool, str, List[str]]:
        log_path = self._find_first_by_patterns(self.LOG_PATTERNS)
        if not log_path:
            return False, "Log file (output.log) not found", []
        try:
            with open(log_path, "r", encoding="utf-8", errors="ignore") as f:
                content = f.read()
        except Exception as e:
            return False, f"Failed to read log file: {e}", []

        # Parse the "K values for local maxima:" line which has k-values in decreasing score order
        # Example: K values for local maxima: [np.int64(6), np.int64(2), np.int64(8)]
        k_values_pattern = r"K values for local maxima:\s*\[([^\]]+)\]"
        k_values_match = re.search(k_values_pattern, content)
        if not k_values_match:
            return False, "K values for local maxima not found in log file", []
        
        # Extract individual k-values from the matched group
        # Handles formats like: np.int64(6), np.int64(2) or just 6, 2
        k_list_str = k_values_match.group(1)
        k_pattern = r"(?:np\.int64\()?(\d+)\)?"
        matches = re.findall(k_pattern, k_list_str)
        if not matches:
            return False, "No k-values found in local maxima list", []
        maxima_list = matches
        return True, f"Found {len(maxima_list)} local maxima: {', '.join(maxima_list)}", maxima_list

    def _write_local_maxima(self, maxima_list: List[str]) -> Tuple[bool, str]:
        try:
            with open(self.maxima_path, "w", encoding="utf-8") as f:
                for maxima in maxima_list:
                    f.write(f"{maxima}\n")
            return True, f"Wrote {len(maxima_list)} local maxima to {self.maxima_path.name}"
        except Exception as e:
            return False, f"Failed to write local maxima file: {e}"

    # ---------------------------
    # Main workflow
    # ---------------------------
    def run(self) -> int:
        events: List[str] = []
        errors: List[str] = []

        ok_pdf, msg_pdf = self._copy_quality_plot()
        (events if ok_pdf else errors).append(msg_pdf)

        ok_max, msg_max, maxima_list = self._parse_local_maxima()
        if ok_max:
            events.append(msg_max)
            ok_w, msg_w = self._write_local_maxima(maxima_list)
            (events if ok_w else errors).append(msg_w)
        else:
            errors.append(msg_max)
            maxima_list = []

        ok_kmax, msg_kmax = self._parse_kmax_shading()
        (events if ok_kmax else errors).append(msg_kmax)
        print(f"Parsed kmax_shading: {self.kmax_shading}")

        self.selected_k = self._select_k_value(maxima_list)
        if self.selected_k is not None:
            events.append(f"Selected k={self.selected_k}")
        else:
            errors.append("No k-value selected (none provided and maxima list empty)")

        if ok_pdf:
            self._write_pdf_titles()
            if self.titles_path.exists():
                events.append(f"PDF titles written to {self.titles_path.name}")

        if self.viewer:
            v = self.viewer
            if v == "vmd":
                v_ok, v_msg = self._prepare_vmd_visualization()
            elif v == "pymol":
                v_ok, v_msg = self._prepare_pymol_visualization()
            elif v == "ngl":
                v_ok, v_msg = self._prepare_ngl_visualization()
            elif v == "chimerax":
                v_ok, v_msg = self._prepare_chimerax_visualization()
            else:
                v_ok, v_msg = False, f"Unknown viewer type: {v}"
            (events if v_ok else errors).append(v_msg)

        if events:
            print("Events:")
            for e in events:
                print(f"  - {e}")
        if errors:
            print("Errors:")
            for e in errors:
                print(f"  - {e}")

        success = self.pdf_path.exists() and self.maxima_path.exists()
        return 0 if success else 1
