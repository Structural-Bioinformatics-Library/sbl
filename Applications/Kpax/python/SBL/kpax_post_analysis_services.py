#!/usr/bin/env python3
"""KPAX post-analysis services module.

Contains the KpaxPostAnalyzer used by the thin runner script.
Implementation of methods preserved from the original script.
"""

import json
import re
import shutil
import subprocess
import sys
import warnings
from datetime import datetime
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Tuple

from vmd_to_chimerax import convert_post_dir  # Core/Molecular_viewers: VMD scene -> ChimeraX script

from SBL.kpax_alignment_graph import KpaxAlignmentGraph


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


class KpaxPostAnalyzer:
    """Locate KPAX outputs, generate a PDF graph, and emit GUI-compatible text.

    Responsibilities
    ----------------
    - Discover KPAX artifacts in ``output_dir`` (log and alignment files).
    - Generate the alignment graph PDF via ``KpaxAlignmentGraph``.
    - Extract protein details and statistics from the log into ``outputText1.txt``.
    - Copy/format the alignment table into ``outputText2.txt`` with indices.
    - Optionally prepare viewer files for VMD, PyMOL, or NGL.

    Attributes
    ----------
    output_dir : Path
        Root directory containing KPAX outputs.
    post_dir : Path
        Destination directory for generated artifacts.
    gap : int
        Gap threshold used by ``KpaxAlignmentGraph`` when building the graph.
    viewer : str | None
        Optional viewer type: ``vmd``, ``pymol``, ``ngl``, or ``chimerax``.
    chains_visible_default : bool
        For NGL assets, whether chains should be visible by default.
    text1_path : Path
        Path to ``outputText1.txt``.
    text2_path : Path
        Path to ``outputText2.txt``.
    fig1_path : Path
        Path to ``outputPDF1.pdf``.
    titles_path : Path
        Path to ``pdftitles.txt``.
    """

    ALIGNMENT_PATTERNS = ("sbl-kpax*alignment.txt",)
    LOG_PATTERNS = ("sbl-kpax*log.txt",)

    def __init__(self, output_dir: Path, post_dir: Path, gap: int = 5, viewer: Optional[str] = None, chains_visible_default: bool = True) -> None:
        """Initialize the analyzer with locations and options.

        Parameters
        ----------
        output_dir : Path
            Directory to scan for KPAX outputs.
        post_dir : Path
            Directory where post-analysis artifacts will be written.
        gap : int, default=5
            Gap threshold forwarded to ``KpaxAlignmentGraph``.
        viewer : str | None, default=None
            Optional viewer type to prepare assets for: ``vmd``, ``pymol``, ``ngl``, or ``chimerax``.
        chains_visible_default : bool, default=True
            For the NGL viewer assets, whether chains are visible by default.
        """
        self.output_dir = output_dir
        self.post_dir = post_dir
        self.gap = gap
        self.viewer = viewer
        self.chains_visible_default = chains_visible_default
        self.post_dir.mkdir(parents=True, exist_ok=True)

        self.text1_path = self.post_dir / "outputText1.txt"  # Log extract
        self.text2_path = self.post_dir / "outputText2.txt"  # Alignment content
        self.fig1_path = self.post_dir / "outputPDF1.pdf"  # Alignment graph
        self.titles_path = self.post_dir / "pdftitles.txt"   # PDF titles mapping

    # ---------------------------
    # Helpers
    # ---------------------------
    def _find_first_by_patterns(self, patterns: Iterable[str]) -> Optional[Path]:
        """Find the first file matching any of the provided glob patterns.

        Search is recursive under ``self.output_dir`` using ``Path.rglob``.

        Parameters
        ----------
        patterns : Iterable[str]
            One or more glob patterns to search for.

        Returns
        -------
        Path | None
            The first matching file path, or ``None`` if none are found.
        """
        for pattern in patterns:
            for p in self.output_dir.rglob(pattern):
                if p.is_file():
                    return p
        return None

    def _render_dot_to_pdf(self, dot_file: Path, pdf_out: Path) -> Tuple[bool, str]:
        """Render a DOT file to PDF using Graphviz ``dot``.

        Notes
        -----
        This helper is provided for completeness but the current workflow
        generates the PDF via ``KpaxAlignmentGraph`` from ``alignment.txt``.

        Parameters
        ----------
        dot_file : Path
            Input DOT graph file path.
        pdf_out : Path
            Output PDF file path to write.

        Returns
        -------
        tuple[bool, str]
            ``(ok, message)``
        """
        dot_exe = shutil.which("dot")
        if dot_exe is None:
            return False, "Graphviz 'dot' executable not found in PATH."
        cmd = [dot_exe, "-Tpdf", str(dot_file), "-o", str(pdf_out)]
        try:
            proc = subprocess.run(
                cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True
            )
        except Exception as e:
            return False, f"Failed to run dot: {e}"
        if proc.returncode != 0:
            return (
                False,
                f"'dot' exited with code {proc.returncode}. stderr:\n{proc.stderr.strip()}",
            )
        return True, f"Rendered {dot_file.name} -> {pdf_out.name}"

    # ---------------------------
    # Viewer preparation helpers
    # ---------------------------
    def _parse_alignment_pairs(self, alignment_path: Path) -> List[Tuple[str, int, str, int]]:
        """Parse alignment pairs into typed tuples.

        Expected row format (robust to spacing): ``"A 3 A 1"``.

        Parameters
        ----------
        alignment_path : Path
            Path to ``alignment.txt``.

        Returns
        -------
        list[tuple[str,int,str,int]]
            Tuples of ``(chain1, resid1, chain2, resid2)``. Lines that cannot
            be parsed are skipped.
        """
        pairs: List[Tuple[str, int, str, int]] = []
        try:
            with open(alignment_path, "r", encoding="utf-8", errors="ignore") as f:
                for line in f:
                    s = line.strip()
                    if not s or s.startswith("#"):
                        continue
                    parts = s.split()
                    if len(parts) < 4:
                        continue
                    c1, r1, c2, r2 = parts[0], parts[1], parts[2], parts[3]
                    try:
                        pairs.append((c1, int(r1), c2, int(r2)))
                    except Exception:
                        continue
        except Exception:
            return []
        return pairs

    @staticmethod
    def _load_ca_coordinates(pdb_path: Path) -> Dict[Tuple[str, int], Tuple[float, float, float]]:
        """Extract CA atom coordinates from a PDB file.

        Parameters
        ----------
        pdb_path : Path
            PDB file path to parse.

        Returns
        -------
        dict[tuple[str,int], tuple[float,float,float]]
            Mapping from ``(chain_id, residue_index)`` to ``(x, y, z)``.
        """
        coords: Dict[Tuple[str, int], Tuple[float, float, float]] = {}
        try:
            with open(pdb_path, "r", encoding="utf-8", errors="ignore") as f:
                for line in f:
                    if not (line.startswith("ATOM") or line.startswith("HETATM")):
                        continue
                    if len(line) < 54:
                        continue
                    atom_name = line[12:16].strip()
                    if atom_name != "CA":
                        continue
                    chain_id = (line[21].strip() or "").strip()
                    try:
                        resid = int(line[22:26].strip())
                        x = float(line[30:38].strip())
                        y = float(line[38:46].strip())
                        z = float(line[46:54].strip())
                    except Exception:
                        continue
                    key = (chain_id, resid)
                    if key not in coords:
                        coords[key] = (x, y, z)
        except Exception:
            return {}
        return coords

    @staticmethod
    def _apply_rigid_transform_to_pdb(src_pdb: Path, dst_pdb: Path, R, t) -> None:
        """Apply a rigid transform to all ATOM/HETATM coordinates in a PDB.

        Parameters
        ----------
        src_pdb : Path
            Source PDB file to read.
        dst_pdb : Path
            Destination PDB file to write.
        R : sequence[sequence[float]]
            3x3 rotation matrix.
        t : sequence[float]
            3D translation vector.
        """
        try:
            with open(src_pdb, "r", encoding="utf-8", errors="ignore") as f:
                lines = f.readlines()
        except Exception:
            return

        def transform_xyz(x, y, z):
            # R @ [x,y,z] + t
            nx = R[0][0]*x + R[0][1]*y + R[0][2]*z + t[0]
            ny = R[1][0]*x + R[1][1]*y + R[1][2]*z + t[1]
            nz = R[2][0]*x + R[2][1]*y + R[2][2]*z + t[2]
            return nx, ny, nz

        out_lines: List[str] = []
        for line in lines:
            if (line.startswith("ATOM") or line.startswith("HETATM")) and len(line) >= 54:
                try:
                    x = float(line[30:38].strip())
                    y = float(line[38:46].strip())
                    z = float(line[46:54].strip())
                    nx, ny, nz = transform_xyz(x, y, z)
                    # Rebuild line with updated coordinates using PDB fixed-width formatting
                    newline = (
                        line[:30]
                        + f"{nx:8.3f}{ny:8.3f}{nz:8.3f}"
                        + line[54:]
                    )
                    out_lines.append(newline)
                except Exception:
                    out_lines.append(line)
            else:
                out_lines.append(line)

        try:
            with open(dst_pdb, "w", encoding="utf-8") as f:
                f.writelines(out_lines)
        except Exception:
            return

    def _align_second_structure_with_kabsch(self, pdb1: Path, pdb2: Path) -> Tuple[bool, str]:
        """Align ``pdb2`` onto ``pdb1`` using CA pairs (Kabsch).

        Pairs are derived from ``alignment.txt`` via ``_parse_alignment_pairs``.

        Parameters
        ----------
        pdb1 : Path
            Reference structure.
        pdb2 : Path
            Target structure (transformed in place on success).

        Returns
        -------
        tuple[bool, str]
            ``(ok, message)``. If prerequisites are missing, returns ``(False, reason)``.
        """
        try:
            import numpy as np  # local import; if unavailable, skip alignment
        except Exception:
            return False, "numpy not available; skipping server-side alignment"

        align_path = self._find_first_by_patterns(self.ALIGNMENT_PATTERNS)
        if not align_path or not align_path.exists():
            return False, "alignment.txt not found; skipping alignment"

        pairs = self._parse_alignment_pairs(align_path)
        if not pairs:
            return False, "no alignment residue pairs parsed"

        ca1 = self._load_ca_coordinates(pdb1)
        ca2 = self._load_ca_coordinates(pdb2)

        A: List[List[float]] = []
        B: List[List[float]] = []
        for c1, r1, c2, r2 in pairs:
            p1 = ca1.get((c1, r1))
            p2 = ca2.get((c2, r2))
            if p1 is None or p2 is None:
                continue
            A.append([p1[0], p1[1], p1[2]])
            B.append([p2[0], p2[1], p2[2]])

        if len(A) < 3 or len(B) < 3:
            return False, f"insufficient CA pairs for alignment (got {len(A)})"

        A_np = np.asarray(A, dtype=float)
        B_np = np.asarray(B, dtype=float)

        # Center
        centroid_A = A_np.mean(axis=0)
        centroid_B = B_np.mean(axis=0)
        AA = A_np - centroid_A
        BB = B_np - centroid_B

        # Covariance: H = B.T @ A to find R such that R @ B ≈ A
        H = BB.T @ AA
        U, S, Vt = np.linalg.svd(H)
        R = Vt.T @ U.T
        if np.linalg.det(R) < 0:
            Vt[-1, :] *= -1
            R = Vt.T @ U.T
        t = centroid_A - R @ centroid_B

        # Apply to pdb2 in place
        try:
            # Convert R,t to lists for _apply_rigid_transform_to_pdb
            Rl = R.tolist()
            tl = t.tolist()
            self._apply_rigid_transform_to_pdb(pdb2, pdb2, Rl, tl)
        except Exception as e:
            return False, f"failed to apply transform: {e}"

        return True, f"Aligned {pdb2.name} to {pdb1.name} using {len(A)} CA pairs"

    def _write_pdf_titles(self, pdf_titles: Dict[str, str]) -> None:
        """Write PDF titles mapping to ``pdftitles.txt``.

        File format is ``<filename>: <Title>`` per line and is consumed by
        GUI PDF viewers to set tab or pane titles.
        """
        try:
            with open(self.titles_path, "w", encoding="utf-8") as f:
                for pdf_file, title in pdf_titles.items():
                    f.write(f"{pdf_file}: {title}\n")
        except Exception as e:
            print(f"Failed to write PDF titles '{self.titles_path}': {e}", file=sys.stderr)

    def _extract_pdb_files_from_log(self) -> List[Path]:
        """Heuristically extract up to two input structures from the KPAX log.

        Heuristics
        ----------
        - Inspect the first ~20 non-empty lines of the first log found
        - Collect tokens ending with ``.pdb``/``.cif``/``.mmcif``
        - Resolve to existing files (absolute or relative to ``output_dir``)

        Returns
        -------
        list[Path]
            Up to two resolved structure paths.
        """
        pdbs: List[Path] = []
        log_path = self._find_first_by_patterns(self.LOG_PATTERNS)
        if not log_path:
            return pdbs
        try:
            with open(log_path, "r", encoding="utf-8", errors="ignore") as f:
                lines = [ln.strip() for ln in f.readlines() if ln.strip()]
        except Exception:
            return pdbs

        max_lines = min(len(lines), 20)
        candidates: List[str] = []
        for i in range(max_lines):
            try:
                import shlex
                toks = shlex.split(lines[i])
            except Exception:
                toks = lines[i].split()
            for t in toks:
                if t.lower().endswith((".pdb", ".cif", ".mmcif")):
                    candidates.append(t)

        seen = set()
        for c in candidates:
            p = Path(c)
            if p.exists():
                resolved = p.resolve()
                if resolved not in seen:
                    pdbs.append(resolved)
                    seen.add(resolved)
            else:
                rel = (self.output_dir / c)
                if rel.exists():
                    resolved = rel.resolve()
                    if resolved not in seen:
                        pdbs.append(resolved)
                        seen.add(resolved)
            if len(pdbs) >= 2:
                break
        return pdbs

    def _copy_structures_to_post(self, pdb_paths: List[Path]) -> List[Path]:
        """Copy up to two structures into ``post_dir``.

        Files are named ``tmp_[pdbid].pdb``. CIF/mmCIF files are
        automatically converted to PDB format for VMD compatibility.

        Parameters
        ----------
        pdb_paths : list[Path]
            Candidate source structures (PDB or CIF format).

        Returns
        -------
        list[Path]
            Destination paths that exist in ``post_dir`` after the copy.
        """
        dests: List[Path] = []
        used_ids: set = set()

        def derive_pdb_id(path: Path, fallback: str) -> str:
            """Derive a canonical 4-char PDB ID if present; else use a sanitized stem.

            Heuristics:
            - Look for a 4-char token matching [0-9][A-Za-z0-9]{3} in the filename (common PDB id),
              e.g., 1FX1, 2XYZ, present in patterns like 'pdb1fx1.ent', 'tmp_1FX1.pdb', etc.
            - Prefer the last match if multiple candidates exist.
            - Fallback to alnum-uppercase of the stem.
            - Guarantee uniqueness across outputs.
            """
            name_lower = path.name.lower()
            matches = re.findall(r"([0-9][a-z0-9]{3})(?=[^a-z0-9]|$)", name_lower)
            pid = matches[-1].upper() if matches else re.sub(r"[^A-Za-z0-9]", "", path.stem).upper()
            if not pid:
                pid = fallback
            base = pid
            k = 1
            while pid in used_ids:
                pid = f"{base}{k}"
                k += 1
            used_ids.add(pid)
            return pid

        for i, src in enumerate(pdb_paths[:2], start=1):
            pdbid = derive_pdb_id(src, f"PROT{i}")
            dst = self.post_dir / f"tmp_{pdbid}.pdb"
            try:
                if src.resolve() != dst.resolve():
                    # Check if source is CIF format - convert to PDB for VMD compatibility
                    if src.suffix.lower() in (".cif", ".mmcif"):
                        if _convert_cif_to_pdb(src, dst):
                            dests.append(dst)
                        else:
                            print(f"Warning: Failed to convert {src.name} to PDB", file=sys.stderr)
                    else:
                        shutil.copyfile(src, dst)
                        dests.append(dst)
                else:
                    dests.append(dst)
            except Exception:
                continue
        return dests

    def prepare_vmd_visualization(self, pdb_paths: List[Path]) -> None:
        """Write a self-contained VMD script (``1.vmd``) to visualize results.

        The script:
        - Loads provided PDB structures
        - Parses selection files from the post directory (protein_*.txt)
        - Builds connected component (CC) molecules per protein with distinct colors
        - Optionally builds an ALL-residues molecule (hidden) per protein
        - Aligns proteins using only aligned residues (CA), then resets the view

        Parameters
        ----------
        pdb_paths : list[Path]
            Up to two structures to load.
        """
        vmd_dest = self.post_dir / "1.vmd"
        try:
            lines: List[str] = []
            add = lines.append
            add("# Auto-generated by kpax_plugin_post_analysis.py\n")
            add("# Self-contained KPAX VMD visualization script\n\n")

            # Clean up any existing molecules to avoid duplicates on re-run
            add("# Cleanup: delete existing molecules so this script is idempotent\n")
            add("foreach mid [molinfo list] { mol delete $mid }\n\n")

            # Viewer preferences
            add("color Display Background white\n")
            add("display projection orthographic\n")
            add("axes location off\n\n")

            # Utility: read residues from file
            add("proc read_residues_from_file {filename} {\n")
            add("    set residues {}\n")
            add("    if {[catch {open $filename r} fp]} { return {} }\n")
            add("    while {[gets $fp line] >= 0} {\n")
            add("        set line [string trim $line]\n")
            add("        if {$line ne \"\" && ![string match \"#*\" $line]} {\n")
            add("            if {[string is integer $line]} { lappend residues $line }\n")
            add("        }\n")
            add("    }\n")
            add("    close $fp\n")
            add("    return $residues\n")
            add("}\n\n")

            # Parse selection files protein_*.txt into a dict {protein -> {cc -> {cc_num->{chain, residues}}, all->{chain,residues}}}
            add("proc parse_selection_files {post_dir} {\n")
            add("    set protein_data [dict create]\n")
            add("    set selection_files [glob -nocomplain [file join $post_dir \"protein_*.txt\"]]\n")
            add("    foreach file $selection_files {\n")
            add("        set filename [file tail $file]\n")
            add("        if {[regexp {protein_(\\d+)_cc_(\\d+)_chain_([A-Za-z0-9]+)\\.txt} $filename -> p cc chain]} {\n")
            add("            set residues [read_residues_from_file $file]\n")
            add("            if {[llength $residues] > 0} {\n")
            add("                if {![dict exists $protein_data $p]} { dict set protein_data $p [dict create] }\n")
            add("                if {![dict exists $protein_data $p cc]} { dict set protein_data $p cc [dict create] }\n")
            add("                dict set protein_data $p cc $cc [dict create chain $chain residues $residues]\n")
            add("            }\n")
            add("        } elseif {[regexp {protein_(\\d+)_chain_([A-Za-z0-9]+)\\.txt} $filename -> p chain]} {\n")
            add("            set residues [read_residues_from_file $file]\n")
            add("            if {[llength $residues] > 0} {\n")
            add("                if {![dict exists $protein_data $p]} { dict set protein_data $p [dict create] }\n")
            add("                dict set protein_data $p all [dict create chain $chain residues $residues]\n")
            add("            }\n")
            add("        }\n")
            add("    }\n")
            add("    return $protein_data\n")
            add("}\n\n")

            # Create CC molecules per protein from original molecules
            # Ordering: 1) structures with chain, 2) CC_ALL (backbone, NewRibbons+Lines), 3) CC1_\d+ (blue), 4) CC2_\d+ (red)
            add("proc create_cc_molecules {original_mol_ids protein_data} {\n")
            add("    # Color palettes: blue for protein 1, red for protein 2\n")
            add("    set colors_p1 {0 23 10 12 14 15}\n")  # blue palette (VMD color IDs)
            add("    set colors_p2 {1 3 4 5 9 13}\n")  # red palette (VMD color IDs)
            add("    set colors_pX {7 8 17 18 19 20}\n")
            add("    set created {}\n")
            add("    set proteins [lsort -integer [dict keys $protein_data]]\n")
            add("    \n")
            add("    # First: Align the second structure to the first (before Step 1)\n")
            add("    if {[llength $original_mol_ids] >= 2} {\n")
            add("        set ref [lindex $original_mol_ids 0]\n")
            add("        if {[dict exists $protein_data 1] && [dict exists [dict get $protein_data 1] all]} {\n")
            add("            set ref_info [dict get $protein_data 1 all]\n")
            add("            set ref_chain [dict get $ref_info chain]\n")
            add("            set ref_res [dict get $ref_info residues]\n")
            add("            set ref_sel [atomselect $ref \"chain $ref_chain and resid [join $ref_res \" \"] and name CA\"]\n")
            add("            for {set i 1} {$i < [llength $original_mol_ids]} {incr i} {\n")
            add("                set tgt [lindex $original_mol_ids $i]\n")
            add("                set p [expr {$i + 1}]\n")
            add("                if {![dict exists $protein_data $p] || ![dict exists [dict get $protein_data $p] all]} { continue }\n")
            add("                set t_info [dict get $protein_data $p all]\n")
            add("                set t_chain [dict get $t_info chain]\n")
            add("                set t_res [dict get $t_info residues]\n")
            add("                set tgt_sel [atomselect $tgt \"chain $t_chain and resid [join $t_res \" \"] and name CA\"]\n")
            add("                if {[$ref_sel num] > 0 && [$tgt_sel num] > 0} {\n")
            add("                    set mat [measure fit $tgt_sel $ref_sel]\n")
            add("                    # Move the entire target molecule\n")
            add("                    set all [atomselect $tgt all]\n")
            add("                    $all move $mat\n")
            add("                    $all delete\n")
            add("                }\n")
            add("                $tgt_sel delete\n")
            add("            }\n")
            add("            $ref_sel delete\n")
            add("        }\n")
            add("    }\n")
            add("    \n")
            add("    # Step 1: Show original structures with chain selection only\n")
            add("    foreach p $proteins {\n")
            add("        set idx [expr {$p - 1}]\n")
            add("        if {$idx >= 0 && $idx < [llength $original_mol_ids]} {\n")
            add("            set src [lindex $original_mol_ids $idx]\n")
            add("            if {[dict exists $protein_data $p all]} {\n")
            add("                set info [dict get $protein_data $p all]\n")
            add("                set chain [dict get $info chain]\n")
            add("                mol modselect 0 $src \"chain $chain\"\n")
            add("                mol modstyle 0 $src \"NewCartoon 0.300000 10.000000 4.100000 0\"\n")
            add("                # Color: blue for protein 1, red for protein 2\n")
            add("                if {$p == 1} { mol modcolor 0 $src \"ColorID 0\" } else { mol modcolor 0 $src \"ColorID 1\" }\n")
            add("                mol modmaterial 0 $src \"Transparent\"\n")
            add("                mol off $src\n")
            add("            } else {\n")
            add("                mol off $src\n")
            add("            }\n")
            add("        }\n")
            add("    }\n")
            add("    \n")
            add("    # Step 2: CC1_ALL and CC2_ALL (backbone only, opaque) - NewRibbons then Lines\n")
            add("    foreach p {1 2} {\n")
            add("        if {![dict exists $protein_data $p]} { continue }\n")
            add("        set idx [expr {$p - 1}]\n")
            add("        if {$idx < 0 || $idx >= [llength $original_mol_ids]} { continue }\n")
            add("        set src [lindex $original_mol_ids $idx]\n")
            add("        if {![dict exists $protein_data $p all]} { continue }\n")
            add("        set info [dict get $protein_data $p all]\n")
            add("        set chain [dict get $info chain]\n")
            add("        set residues [dict get $info residues]\n")
            add("        set sel [atomselect $src \"chain $chain and resid [join $residues \" \"] and backbone\"]\n")
            add("        if {[$sel num] > 0} {\n")
            add("            # Blue for p=1, Red for p=2\n")
            add("            if {$p == 1} { set color_id 0 } else { set color_id 1 }\n")
            add("            # NewRibbons representation\n")
            add("            set tmp \"temp_all_ribbon_${p}_[clock seconds].pdb\"\n")
            add("            $sel writepdb $tmp\n")
            add("            set new_id [mol new $tmp]\n")
            add("            if {[file exists $tmp]} { file delete $tmp }\n")
            add("            mol rename $new_id \"CC${p}_ALL\"\n")
            add("            mol modstyle 0 $new_id \"NewRibbons 0.300000 10.000000 4.100000 0\"\n")
            add("            mol modcolor 0 $new_id \"ColorID $color_id\"\n")
            add("            mol modmaterial 0 $new_id \"Opaque\"\n")
            add("            lappend created $new_id\n")
            add("            # Lines representation (same selection)\n")
            add("            set tmp2 \"temp_all_lines_${p}_[clock seconds].pdb\"\n")
            add("            $sel writepdb $tmp2\n")
            add("            set new_id2 [mol new $tmp2]\n")
            add("            if {[file exists $tmp2]} { file delete $tmp2 }\n")
            add("            mol rename $new_id2 \"CC${p}_ALL_Lines\"\n")
            add("            mol modstyle 0 $new_id2 \"Lines\"\n")
            add("            mol modcolor 0 $new_id2 \"ColorID $color_id\"\n")
            add("            mol modmaterial 0 $new_id2 \"Opaque\"\n")
            add("            lappend created $new_id2\n")
            add("        }\n")
            add("        $sel delete\n")
            add("    }\n")
            add("    \n")
            add("    # Step 3: CC1_\\d+ selections (blue palette, NewRibbons)\n")
            add("    if {[dict exists $protein_data 1]} {\n")
            add("        set p 1\n")
            add("        set idx 0\n")
            add("        set src [lindex $original_mol_ids $idx]\n")
            add("        set palette $colors_p1\n")
            add("        set pi 0\n")
            add("        if {[dict exists $protein_data $p cc]} {\n")
            add("            set cc_map [dict get $protein_data $p cc]\n")
            add("            foreach cc [lsort -integer [dict keys $cc_map]] {\n")
            add("                set info [dict get $cc_map $cc]\n")
            add("                set chain [dict get $info chain]\n")
            add("                set residues [dict get $info residues]\n")
            add("                set sel [atomselect $src \"chain $chain and resid [join $residues \" \"]\"]\n")
            add("                if {[$sel num] > 0} {\n")
            add("                    set tmp \"temp_cc_${p}_${cc}_[clock seconds].pdb\"\n")
            add("                    $sel writepdb $tmp\n")
            add("                    set new_id [mol new $tmp]\n")
            add("                    if {[file exists $tmp]} { file delete $tmp }\n")
            add("                    set color_id [lindex $palette [expr {$pi % [llength $palette]}]]\n")
            add("                    incr pi\n")
            add("                    mol rename $new_id \"CC${p}_${cc}\"\n")
            add("                    mol modstyle 0 $new_id \"NewRibbons 0.300000 10.000000 4.100000 0\"\n")
            add("                    mol modcolor 0 $new_id \"ColorID $color_id\"\n")
            add("                    lappend created $new_id\n")
            add("                }\n")
            add("                $sel delete\n")
            add("            }\n")
            add("        }\n")
            add("    }\n")
            add("    \n")
            add("    # Step 4: CC2_\\d+ selections (red palette, NewRibbons)\n")
            add("    if {[dict exists $protein_data 2]} {\n")
            add("        set p 2\n")
            add("        set idx 1\n")
            add("        if {$idx < [llength $original_mol_ids]} {\n")
            add("            set src [lindex $original_mol_ids $idx]\n")
            add("            set palette $colors_p2\n")
            add("            set pi 0\n")
            add("            if {[dict exists $protein_data $p cc]} {\n")
            add("                set cc_map [dict get $protein_data $p cc]\n")
            add("                foreach cc [lsort -integer [dict keys $cc_map]] {\n")
            add("                    set info [dict get $cc_map $cc]\n")
            add("                    set chain [dict get $info chain]\n")
            add("                    set residues [dict get $info residues]\n")
            add("                    set sel [atomselect $src \"chain $chain and resid [join $residues \" \"]\"]\n")
            add("                    if {[$sel num] > 0} {\n")
            add("                        set tmp \"temp_cc_${p}_${cc}_[clock seconds].pdb\"\n")
            add("                        $sel writepdb $tmp\n")
            add("                        set new_id [mol new $tmp]\n")
            add("                        if {[file exists $tmp]} { file delete $tmp }\n")
            add("                        set color_id [lindex $palette [expr {$pi % [llength $palette]}]]\n")
            add("                        incr pi\n")
            add("                        mol rename $new_id \"CC${p}_${cc}\"\n")
            add("                        mol modstyle 0 $new_id \"NewRibbons 0.300000 10.000000 4.100000 0\"\n")
            add("                        mol modcolor 0 $new_id \"ColorID $color_id\"\n")
            add("                        lappend created $new_id\n")
            add("                    }\n")
            add("                    $sel delete\n")
            add("                }\n")
            add("            }\n")
            add("        }\n")
            add("    }\n")
            add("    return $created\n")
            add("}\n\n")

            # Load structures
            add("# Load original structures (hidden)\n")
            add("set original_mol_ids {}\n")
            for p in pdb_paths[:2]:
                add(f"if {{[file exists {{{p.as_posix()}}}]}} {{\n")
                add(f"    mol new {{{p.as_posix()}}}\n")
                add("    set mid [molinfo top]\n")
                add("    lappend original_mol_ids $mid\n")
                add("    mol off $mid\n")
                add("}\n")
            add("\n")

            # Determine post_dir (directory of this script)
            add("# Determine post directory from this script's location\n")
            add("set post_dir [file dirname [info script]]\n")
            add("# Parse selections and build CC molecules (alignment happens inside)\n")
            add("set protein_data [parse_selection_files $post_dir]\n")
            add("set created [create_cc_molecules $original_mol_ids $protein_data]\n")
            add("# Final view\n")
            add("display resetview\n")
            add("display update\n")

            with open(vmd_dest, "w", encoding="utf-8") as f:
                f.writelines(lines)
            print(f"VMD script created: {vmd_dest}")
        except Exception as e:
            print(f"Failed to write VMD script: {e}")

    def prepare_pymol_visualization(self, pdb_paths: List[Path]) -> None:
        """Write a self-contained PyMOL script (``1.py``) that mirrors GUI behavior.

        The script:
        - Loads the provided structures as protein_1, protein_2
        - Sets global cartoon/display preferences
        - Parses post/protein_*.txt selection files
        - Aligns proteins using 'ALL' selections (CA) if available
        - Creates CC objects per protein with distinct colors
        - Creates ALL object per protein (hidden, lines)
        - Orients and refreshes the view

        Parameters
        ----------
        pdb_paths : list[Path]
            Up to two structures to load.
        """
        py_dest = self.post_dir / "1.py"
        try:
            lines: List[str] = []
            add = lines.append
            add("from pymol import cmd\n")
            add("import os, re, glob\n")
            add("cmd.reinitialize()\n")
            add("# Global visualization settings\n")
            # Defensive cleanup in case reinitialize is not desired or skipped by environment
            add("try:\n    cmd.delete('CC*')\n    cmd.delete('protein_*')\nexcept Exception:\n    pass\n")
            
            add("cmd.bg_color('white')\n")
            add("cmd.set('cartoon_fancy_helices', 1)\n")
            add("cmd.set('cartoon_smooth_loops', 1)\n")
            add("cmd.set('cartoon_ring_mode', 3)\n")
            add("cmd.set('cartoon_side_chain_helper', 1)\n")
            add("cmd.set('cartoon_cylindrical_helices', 0)\n")
            add("try:\n    cmd.set('cartoon_highlight_color', 'grey50')\nexcept Exception:\n    pass\n")

            # Load structures as protein_1, protein_2
            for i, p in enumerate(pdb_paths[:2], start=1):
                add(f"cmd.load('{p.as_posix()}', 'protein_{i}')\n")
            add("cmd.hide('everything', 'protein_*')\n")
            add("cmd.show('cartoon', 'protein_*')\n")

            add(f"post_dir = '{self.post_dir}'\n")

            # Parse selection files into protein_data
            add("protein_data = {}  # p -> {'cc': {cc: {'chain':C, 'residues':[int]}}, 'all': {'chain':C,'residues':[int]}}\n")
            add("for file_path in glob.glob(os.path.join(post_dir, 'protein_*.txt')):\n")
            add("    name = os.path.basename(file_path)\n")
            add("    m_cc = re.match(r'protein_(\\d+)_cc_(\\d+)_chain_([A-Za-z0-9]+)\\.txt', name)\n")
            add("    m_all = re.match(r'protein_(\\d+)_chain_([A-Za-z0-9]+)\\.txt', name)\n")
            add("    residues = []\n")
            add("    try:\n")
            add("        with open(file_path, 'r') as f:\n")
            add("            for line in f:\n")
            add("                line=line.strip()\n")
            add("                if not line or line.startswith('#'):\n")
            add("                    continue\n")
            add("                try:\n")
            add("                    residues.append(int(line))\n")
            add("                except Exception:\n")
            add("                    pass\n")
            add("    except Exception:\n")
            add("        residues = []\n")
            add("    if m_cc and residues:\n")
            add("        p = int(m_cc.group(1)); cc = int(m_cc.group(2)); chain = m_cc.group(3)\n")
            add("        protein_data.setdefault(p, {}).setdefault('cc', {})[cc] = {'chain': chain, 'residues': residues}\n")
            add("    elif m_all and residues:\n")
            add("        p = int(m_all.group(1)); chain = m_all.group(2)\n")
            add("        protein_data.setdefault(p, {})['all'] = {'chain': chain, 'residues': residues}\n")

            # Create CC and ALL objects per protein
            # Ordering: 1) structures with chain, 2) CC_ALL (backbone, NewRibbons+Lines), 3) CC1_\d+ (blue), 4) CC2_\d+ (red)
            add("def create_objects(protein_data):\n")
            add("    palette1 = ['blue','deepteal','slate','purpleblue','density','marine']\n")
            add("    palette2 = ['red','firebrick','salmon','deepsalmon','raspberry','tv_red']\n")
            add("    paletteX = ['green','lime','forest','olive','tv_green','chartreuse']\n")
            add("    \n")
            add("    # First: Align the second structure to the first (before Step 1)\n")
            add("    pnums = sorted(protein_data.keys())\n")
            add("    if len(pnums) >= 2 and 1 in protein_data and 'all' in protein_data[1]:\n")
            add("        ref = protein_data[1]['all']\n")
            add("        ref_sel = 'protein_1 and chain ' + str(ref['chain']) + ' and resi ' + '+'.join(map(str, ref['residues'])) + ' and name CA'\n")
            add("        for p in pnums:\n")
            add("            if p == 1: continue\n")
            add("            info = protein_data.get(p, {}).get('all')\n")
            add("            if not info: continue\n")
            add("            tgt_sel = f'protein_{p} and chain ' + str(info['chain']) + ' and resi ' + '+'.join(map(str, info['residues'])) + ' and name CA'\n")
            add("            try:\n")
            add("                cmd.align(tgt_sel, ref_sel)\n")
            add("            except Exception:\n")
            add("                pass\n")
            add("    \n")
            add("    # Step 1: Show original structures with chain selection only\n")
            add("    for p in sorted(protein_data.keys()):\n")
            add("        orig = f'protein_{p}'\n")
            add("        info_all = protein_data[p].get('all')\n")
            add("        if info_all:\n")
            add("            chain = info_all['chain']\n")
            add("            # Color: blue for protein 1, red for protein 2\n")
            add("            color = 'blue' if p == 1 else 'red'\n")
            add("            try:\n")
            add("                cmd.show('cartoon', f'{orig} and chain {chain}')\n")
            add("                cmd.color(color, orig)\n")
            add("                cmd.set('cartoon_transparency', 0.5, orig)\n")
            add("                cmd.disable(orig)\n")
            add("            except Exception: pass\n")
            add("        else:\n")
            add("            try: cmd.disable(orig)\n")
            add("            except Exception: pass\n")
            add("    \n")
            add("    # Step 2: CC1_ALL and CC2_ALL (backbone only, opaque) - NewRibbons then Lines\n")
            add("    for p in [1, 2]:\n")
            add("        if p not in protein_data: continue\n")
            add("        orig = f'protein_{p}'\n")
            add("        info_all = protein_data[p].get('all')\n")
            add("        if not info_all: continue\n")
            add("        chain = info_all['chain']; res = info_all['residues']\n")
            add("        if not res: continue\n")
            add("        resi = '+'.join(map(str, res))\n")
            add("        color = 'blue' if p == 1 else 'red'\n")
            add("        # NewRibbons representation (cartoon in PyMOL)\n")
            add("        obj_ribbon = f'CC{p}_ALL'\n")
            add("        sel = f'({orig}) and chain {chain} and resi {resi} and backbone'\n")
            add("        try:\n")
            add("            cmd.create(obj_ribbon, sel)\n")
            add("            cmd.show('ribbon', obj_ribbon)\n")
            add("            cmd.color(color, obj_ribbon)\n")
            add("        except Exception: pass\n")
            add("        # Lines representation\n")
            add("        obj_lines = f'CC{p}_ALL_Lines'\n")
            add("        try:\n")
            add("            cmd.create(obj_lines, sel)\n")
            add("            cmd.show('lines', obj_lines)\n")
            add("            cmd.color(color, obj_lines)\n")
            add("        except Exception: pass\n")
            add("    \n")
            add("    # Step 3: CC1_\\d+ selections (blue palette, NewRibbons/cartoon)\n")
            add("    if 1 in protein_data:\n")
            add("        p = 1\n")
            add("        orig = f'protein_{p}'\n")
            add("        pal = palette1\n")
            add("        i = 0\n")
            add("        cc_map = protein_data[p].get('cc', {})\n")
            add("        for cc in sorted(cc_map.keys()):\n")
            add("            info = cc_map[cc]\n")
            add("            chain = info['chain']; res = info['residues']\n")
            add("            if not res: continue\n")
            add("            resi = '+'.join(map(str, res))\n")
            add("            obj = f'CC{p}_{cc}'\n")
            add("            sel = f'({orig}) and chain {chain} and resi {resi}'\n")
            add("            try:\n")
            add("                cmd.create(obj, sel)\n")
            add("                cmd.show('ribbon', obj)\n")
            add("                cmd.color(pal[i % len(pal)], obj)\n")
            add("                i += 1\n")
            add("            except Exception: pass\n")
            add("    \n")
            add("    # Step 4: CC2_\\d+ selections (red palette, NewRibbons/cartoon)\n")
            add("    if 2 in protein_data:\n")
            add("        p = 2\n")
            add("        orig = f'protein_{p}'\n")
            add("        pal = palette2\n")
            add("        i = 0\n")
            add("        cc_map = protein_data[p].get('cc', {})\n")
            add("        for cc in sorted(cc_map.keys()):\n")
            add("            info = cc_map[cc]\n")
            add("            chain = info['chain']; res = info['residues']\n")
            add("            if not res: continue\n")
            add("            resi = '+'.join(map(str, res))\n")
            add("            obj = f'CC{p}_{cc}'\n")
            add("            sel = f'({orig}) and chain {chain} and resi {resi}'\n")
            add("            try:\n")
            add("                cmd.create(obj, sel)\n")
            add("                cmd.show('ribbon', obj)\n")
            add("                cmd.color(pal[i % len(pal)], obj)\n")
            add("                i += 1\n")
            add("            except Exception: pass\n")

            add("create_objects(protein_data)\n")
            add("cmd.orient()\ncmd.zoom()\ncmd.refresh()\n")
            with open(py_dest, "w", encoding="utf-8") as f:
                f.writelines(lines)
            print(f"PyMOL script created: {py_dest}")
        except Exception as e:
            print(f"Failed to write PyMOL script: {e}")

    def prepare_chimerax_visualization(self, pdb_paths: List[Path]) -> None:
        """Write post/1_chimerax.py from post/1.vmd: the ChimeraX plugin shows the scene of the VMD plugin: the VMD script is written as for the VMD
        viewer, then converted (see vmd_to_chimerax; each VMD molecule becomes a ChimeraX model).
        Open it in ChimeraX with: open 1_chimerax.py
        """
        self.prepare_vmd_visualization(pdb_paths)
        out = convert_post_dir(self.post_dir)
        if out:
            print(f"ChimeraX script created: {out}")

    def prepare_ngl_visualization(self, pdb_paths: List[Path]) -> None:
        """Prepare assets for the NGL viewer (aligned with the Panel GUI).

        - Ensure `structure_*.pdb` exist in `post/` (copied from inputs)
        - Write `structures.json` listing those files
        - Parse `protein_*.txt` selections in `post/` and write `selections.json`
        - Ensure a `graphics.json` stub exists (cylinders/triangles/texts)
        Also writes a convenience combined `1.json` for backward compatibility.

        Parameters
        ----------
        pdb_paths : list[Path]
            Up to two structures to include; the second is pre-aligned if possible.

        Files written
        -------------
        - ``structure_*.pdb``
        - ``structures.json``
        - ``selections.json``
        - ``graphics.json`` (if absent)
        - ``1.json`` (combined convenience file)
        """
        try:
            copied = self._copy_structures_to_post(pdb_paths)
            if not copied:
                copied = [p for p in pdb_paths[:2] if p and p.exists()]

            # If we have two structures, pre-align the 2nd onto the 1st using alignment.txt CA pairs
            if len(copied) >= 2:
                try:
                    ok, msg = self._align_second_structure_with_kabsch(copied[0], copied[1])
                    print(f"NGL pre-alignment: {msg}")
                except Exception as e:
                    print(f"NGL pre-alignment failed: {e}")

            # structures.json (after any alignment so filenames remain consistent)
            # Keep legacy simple list for compatibility
            structures_files = [p.name for p in copied]
            with open(self.post_dir / "structures.json", "w", encoding="utf-8") as f:
                json.dump({"structures": structures_files}, f, indent=2)

            # Helper to compress residue lists into inclusive ranges [[a,b], ...]
            def _compress_ranges(nums):
                if not nums:
                    return []
                try:
                    nums = sorted(set(int(n) for n in nums))
                except Exception:
                    return []
                ranges = []
                s = e = nums[0]
                for n in nums[1:]:
                    if n == e + 1:
                        e = n
                    else:
                        ranges.append([s, e])
                        s = e = n
                ranges.append([s, e])
                return ranges

            # Parse selections into proteins dict: p -> { cc: {num:{chain,res}}, all:{chain,res} }
            proteins: Dict[int, Dict[str, dict]] = {}
            for path in self.post_dir.glob("protein_*.txt"):
                try:
                    name = path.name
                    txt = path.read_text(encoding="utf-8", errors="ignore").splitlines()
                    residues = [int(l.strip()) for l in txt if l.strip() and not l.strip().startswith("#")]
                except Exception:
                    residues = []
                if not residues:
                    continue
                if re.match(r"protein_\d+_cc_\d+_chain_[A-Za-z0-9]+\.txt\Z", name):
                    parts = name.replace(".txt", "").split("_")
                    try:
                        p = int(parts[1])
                        ccnum = int(parts[3])
                        chain = parts[5]
                    except Exception:
                        continue
                    prot = proteins.setdefault(p, {})
                    ccs = prot.setdefault("cc", {})
                    ccs[ccnum] = {"chain": chain, "res": _compress_ranges(residues)}
                elif re.match(r"protein_\d+_chain_[A-Za-z0-9]+\.txt\Z", name):
                    parts = name.replace(".txt", "").split("_")
                    try:
                        p = int(parts[1])
                        chain = parts[3]
                    except Exception:
                        continue
                    proteins.setdefault(p, {})["all"] = {"chain": chain, "res": _compress_ranges(residues)}

            selections_out = {"proteins": []}
            for p in sorted(proteins.keys()):
                entry = {"protein": p}
                if "cc" in proteins[p]:
                    entry["cc"] = [{"num": k, **v} for k, v in sorted(proteins[p]["cc"].items())]
                if "all" in proteins[p]:
                    entry["all"] = proteins[p]["all"]
                selections_out["proteins"].append(entry)

            with open(self.post_dir / "selections.json", "w", encoding="utf-8") as f:
                json.dump(selections_out, f, indent=2)

            # graphics.json stub (Panel copies this into ngl_viewer if present)
            graphics_path = self.post_dir / "graphics.json"
            if not graphics_path.exists():
                with open(graphics_path, "w", encoding="utf-8") as f:
                    json.dump({"cylinders": [], "triangles": [], "texts": []}, f, indent=2)

            # Build 1.json using viewer schema with named structures and name-based selections
            # Color palettes for CC selections (as hex strings for NGL)
            blue_palette = ["#0000FF", "#00BFFF", "#1E90FF", "#4169E1", "#6495ED", "#87CEEB"]
            red_palette = ["#FF0000", "#FF6347", "#FF4500", "#DC143C", "#B22222", "#CD5C5C"]

            # 1) Structures descriptors with 'name' from pdbid and 'file' from tmp_[pdbid].pdb
            #    Selection: chain only (first in ordering)
            structures_desc = []
            struct_names_by_index: List[str] = []
            struct_chains_by_index: List[str] = []
            for idx, p in enumerate(copied):
                # Derive pdbid from filename 'tmp_[PDBID].pdb'
                m = re.match(r"tmp_([A-Za-z0-9]+)\\.pdb\Z", p.name, re.IGNORECASE)
                pdbid = (m.group(1).upper() if m else re.sub(r"[^A-Za-z0-9]", "", p.stem).upper() or p.stem)
                # Ensure no 'TMP' prefix leaks into the structure name
                pdbid = re.sub(r"^TMP_?", "", pdbid, flags=re.IGNORECASE)
                # Get chain from proteins dict (protein indices are 1-based)
                protein_idx = idx + 1
                chain = proteins.get(protein_idx, {}).get("all", {}).get("chain", "")
                chain_selection = f":{chain}" if chain else "protein"
                # Color: blue for structure 1, red for structure 2 (as hex string)
                color = "#0000FF" if idx == 0 else "#FF0000"
                structures_desc.append({
                    "name": pdbid,
                    "file": p.name,
                    "rep": "cartoon",
                    "selection": chain_selection,
                    "opacity": 0.5,
                    "color": color,
                    "visible": False
                })
                struct_names_by_index.append(pdbid)
                struct_chains_by_index.append(chain)

            # 2) Selections array - ordered as requested
            selections_array = []

            # Helper to build NGL selection from ranges
            def _build_ngl_selection(chain: str, ranges: list, backbone_only: bool = False) -> str:
                parts = []
                for r in ranges:
                    try:
                        s, e = int(r[0]), int(r[1])
                        parts.append(f"{s}-{e}")
                    except Exception:
                        continue
                residues_expr = " or ".join(parts) if parts else ""
                if chain and residues_expr:
                    sele = f":{chain} and ({residues_expr})"
                elif chain:
                    sele = f":{chain}"
                else:
                    sele = residues_expr or "protein"
                if backbone_only:
                    sele = f"({sele}) and backbone"
                return sele

            # 2a) CC1_ALL and CC2_ALL (backbone only, opaque) - NewRibbons style, then Lines style
            for protein_idx in sorted(proteins.keys()):
                if protein_idx > 2:
                    continue  # Only CC1 and CC2
                mapping_name = struct_names_by_index[min(max(protein_idx - 1, 0), len(struct_names_by_index)-1)] if struct_names_by_index else None
                all_info = proteins.get(protein_idx, {}).get("all")
                if all_info:
                    chain = all_info.get("chain", "")
                    ranges = all_info.get("res", [])
                    sele = _build_ngl_selection(chain, ranges, backbone_only=True)
                    color = "#0000FF" if protein_idx == 1 else "#FF0000"  # blue for CC1, red for CC2
                    # NewRibbons style entry (cartoon in NGL)
                    sel_entry_ribbon = {
                        "name": f"CC{protein_idx}_ALL",
                        "selection": sele,
                        "rep": "cartoon",
                        "opacity": 1.0,
                        "color": color,
                        "visible": True
                    }
                    if mapping_name:
                        sel_entry_ribbon["structure"] = mapping_name
                    else:
                        sel_entry_ribbon["compIndex"] = max(protein_idx - 1, 0)
                    selections_array.append(sel_entry_ribbon)
                    # Lines style entry
                    sel_entry_lines = {
                        "name": f"CC{protein_idx}_ALL_Lines",
                        "selection": sele,
                        "rep": "licorice",
                        "opacity": 1.0,
                        "color": color,
                        "visible": True
                    }
                    if mapping_name:
                        sel_entry_lines["structure"] = mapping_name
                    else:
                        sel_entry_lines["compIndex"] = max(protein_idx - 1, 0)
                    selections_array.append(sel_entry_lines)

            # 2b) CC1_\d+ selections (blue palette, cartoon style)
            if 1 in proteins:
                mapping_name = struct_names_by_index[0] if struct_names_by_index else None
                cc_map = proteins[1].get("cc", {})
                for ci, ccnum in enumerate(sorted(cc_map.keys())):
                    info = cc_map[ccnum]
                    chain = info.get("chain", "")
                    ranges = info.get("res", [])
                    sele = _build_ngl_selection(chain, ranges, backbone_only=False)
                    color = blue_palette[ci % len(blue_palette)]
                    base_name = mapping_name or "PROT1"
                    pdbid_for_name = re.sub(r"^TMP_?", "", base_name, flags=re.IGNORECASE)
                    sel_name = f"{pdbid_for_name}_CC_{ccnum}"
                    sel_entry = {
                        "name": sel_name,
                        "selection": sele,
                        "rep": "cartoon",
                        "opacity": 0.8,
                        "color": color,
                        "visible": True
                    }
                    if mapping_name:
                        sel_entry["structure"] = mapping_name
                    else:
                        sel_entry["compIndex"] = 0
                    selections_array.append(sel_entry)

            # 2c) CC2_\d+ selections (red palette, cartoon style)
            if 2 in proteins:
                mapping_name = struct_names_by_index[1] if len(struct_names_by_index) > 1 else (struct_names_by_index[0] if struct_names_by_index else None)
                cc_map = proteins[2].get("cc", {})
                for ci, ccnum in enumerate(sorted(cc_map.keys())):
                    info = cc_map[ccnum]
                    chain = info.get("chain", "")
                    ranges = info.get("res", [])
                    sele = _build_ngl_selection(chain, ranges, backbone_only=False)
                    color = red_palette[ci % len(red_palette)]
                    base_name = mapping_name or "PROT2"
                    pdbid_for_name = re.sub(r"^TMP_?", "", base_name, flags=re.IGNORECASE)
                    sel_name = f"{pdbid_for_name}_CC_{ccnum}"
                    sel_entry = {
                        "name": sel_name,
                        "selection": sele,
                        "rep": "cartoon",
                        "opacity": 0.8,
                        "color": color,
                        "visible": True
                    }
                    if mapping_name:
                        sel_entry["structure"] = mapping_name
                    else:
                        sel_entry["compIndex"] = 1
                    selections_array.append(sel_entry)

            # Load graphics.json (or empty object)
            try:
                graphics_obj = json.loads((self.post_dir / "graphics.json").read_text())
            except Exception:
                graphics_obj = {}

            combined = {
                "structures": structures_desc,
                "selections": selections_array,
                "graphics": graphics_obj,
                "preferences": {"chainsVisibleByDefault": bool(self.chains_visible_default)}
            }
            with open(self.post_dir / "1.json", "w", encoding="utf-8") as f:
                json.dump(combined, f, indent=2)

            print(f"NGL assets created: structures.json, selections.json, graphics.json, 1.json in {self.post_dir}")
        except Exception as e:
            print(f"Failed to prepare NGL visualization: {e}")

    def prepare_viewer_files(self) -> None:
        """Prepare visualization files based on the requested viewer type.

        If no input structures can be discovered from the log, falls back to
        enumerating ``*.pdb`` files under ``output_dir``. Copied structures in
        ``post_dir`` are then used for all viewers for portability.
        """
        if not self.viewer:
            return
        pdbs = self._extract_pdb_files_from_log()
        if not pdbs:
            try:
                pdbs = list(self.output_dir.rglob("*.pdb"))[:2]
            except Exception:
                pdbs = []
        if not pdbs:
            print("No input structures found; skipping viewer file generation.")
            return
        copied = self._copy_structures_to_post(pdbs)
        assets = copied if copied else pdbs
        v = self.viewer.lower()
        if v == "vmd":
            self.prepare_vmd_visualization(assets)
        elif v == "pymol":
            self.prepare_pymol_visualization(assets)
        elif v == "ngl":
            self.prepare_ngl_visualization(assets)
        elif v == "chimerax":
            self.prepare_chimerax_visualization(assets)
        else:
            print(f"Unknown viewer type: {self.viewer}")

    # ---------------------------
    # Log parsing
    # ---------------------------
    def _extract_protein_details_and_statistics(self, lines: List[str]) -> List[str]:
        """Extract protein details and statistics sections from the log.

        Logic
        -----
        - Locate the "Details for each protein" section and keep specific fields
          (structure lines, number of chains/residues).
        - Locate the "Statistics" section within the alignment module and format
          numeric values to two decimals for readability.
        """
        extracted: List[str] = []
        i = 0
        n = len(lines)

        while i < n:
            line = lines[i].strip()
            if line.startswith("Details for each protein"):
                extracted.append(line)
                i += 1
                break
            i += 1

        while i < n:
            line = lines[i].strip()

            if ("Starting module" in line or
                "Ending module" in line or
                "Iterative alignment" in line):
                break

            if (line.startswith("-- structure") or
                "Number of chains:" in line or
                "Number of residues:" in line):
                extracted.append(line)

            i += 1

        while i < n:
            line = lines[i].strip()
            if line == "Statistics:":
                extracted.append(line)
                i += 1
                break
            i += 1

        while i < n:
            line = lines[i].strip()

            # Stop at Report... or end of module
            if (line.startswith("Report") or
                "Ending module" in line or
                line == ""):
                break

            # Process statistics lines and format numbers
            if any(stat in line for stat in [
                "Alignment length:",
                "Alignment score",
                "Alignment identity percentage:",
                "Alignment similarity percentage:",
                "Alignment lRMSD",
                "Alignment dRMSD"
            ]):
                # Alignment length should be an integer, others get 2 decimal places
                if "Alignment length:" in line:
                    formatted_line = self._format_statistics_line(line, as_integer=True)
                else:
                    formatted_line = self._format_statistics_line(line)
                extracted.append(formatted_line)

            i += 1

        return extracted

    def _format_statistics_line(self, line: str, as_integer: bool = False) -> str:
        """
        Format a statistics line to show numbers with 2 decimal places (or as integer).
        
        Parameters
        ----------
        line : str
            The statistics line to format.
        as_integer : bool, default=False
            If True, format the value as an integer instead of 2 decimal places.
        """
        # Extract the numeric value using regex
        match = re.search(r':\s*([\d.]+)', line)
        if match:
            try:
                value = float(match.group(1))
                # Format as integer or 2 decimal places
                if as_integer:
                    formatted_value = str(int(value))
                else:
                    formatted_value = f"{value:.2f}"
                # Replace the original value with formatted one
                formatted_line = re.sub(r':\s*[\d.]+', f': {formatted_value}', line)
                return formatted_line
            except ValueError:
                pass
        
        return line

    def _parse_log(self) -> Tuple[List[str], List[str], List[str]]:
        """Parse the log and extract protein details/statistics.

        Returns
        -------
        tuple[list[str], list[str], list[str]]
            ``(events, warnings, extracted_lines)``
        """
        events: List[str] = []
        warns: List[str] = []
        extracted: List[str] = []

        log_path = self._find_first_by_patterns(self.LOG_PATTERNS)
        if not log_path:
            warns.append(
                "Log not found (patterns: sbl-kpax*log.txt); outputText1.txt will be empty."
            )
            return events, warns, extracted

        try:
            with open(log_path, "r", encoding="utf-8", errors="ignore") as f:
                lines = f.readlines()
        except Exception as e:
            warns.append(f"Failed to read log: {log_path.name}: {e}")
            return events, warns, extracted

        extracted = self._extract_protein_details_and_statistics(lines)
        
        if extracted:
            events.append(f"Extracted protein details and statistics from {log_path.name} ({len(extracted)} lines)")
        else:
            warns.append("Protein details and statistics sections not found in log file.")

        return events, warns, extracted

    def _copy_alignment_file(self) -> Tuple[List[str], List[str]]:
        """Copy ``alignment.txt`` content to ``outputText2.txt`` with indices.

        Adds a header row and right-aligns indices for clean display.

        Returns
        -------
        tuple[list[str], list[str]]
            ``(events, warnings)``
        """
        events: List[str] = []
        warns: List[str] = []

        alignment_path = self._find_first_by_patterns(self.ALIGNMENT_PATTERNS)
        if not alignment_path:
            warns.append(
                "Alignment file not found (patterns: sbl-kpax*alignment.txt); outputText2.txt will be empty."
            )
            return events, warns

        try:
            with open(alignment_path, "r", encoding="utf-8", errors="ignore") as f:
                content = f.read().strip()
            
            with open(self.text2_path, "w", encoding="utf-8") as f:
                # Add header as the first row
                f.write("#: (C1,R1) (C2,R2)\n")
                
                # Process each line and add index
                if content:
                    lines = content.split('\n')
                    
                    # Filter out empty lines for processing
                    non_empty_lines = [line for line in lines if line.strip()]
                    
                    # Calculate the maximum index width for alignment
                    max_index_width = len(str(len(non_empty_lines)))
                    
                    for i, line in enumerate(lines, start=1):
                        if line.strip():  # Only process non-empty lines
                            # Parse the alignment line (assuming format: "A 3 A 1")
                            parts = line.strip().split()
                            if len(parts) >= 4:
                                chain1, resid1, chain2, resid2 = parts[0], parts[1], parts[2], parts[3]
                                # Format: Index: (chain1,resid1) (chain2,resid2)
                                formatted_line = f"{i:>{max_index_width}}: ({chain1},{resid1}) ({chain2},{resid2})"
                                f.write(f"{formatted_line}\n")
                            else:
                                # Fallback for lines that don't match expected format
                                f.write(f"{i:>{max_index_width}}: {line}\n")
                        else:
                            # Keep empty lines with index
                            f.write(f"{i:>{max_index_width}}: \n")
        
            events.append(f"Copied alignment file with indices: {alignment_path.name} -> {self.text2_path.name}")
        except Exception as e:
            warns.append(f"Failed to copy alignment file: {alignment_path.name}: {e}")

        return events, warns

    # ---------------------------
    # Main workflow
    # ---------------------------
    def run(self) -> int:
        """Execute the KPAX post-analysis workflow.

        Steps
        -----
        1. Build the alignment graph PDF via ``KpaxAlignmentGraph``.
        2. Optionally prepare viewer assets (VMD/PyMOL/NGL).
        3. Extract protein details/statistics to ``outputText1.txt``.
        4. Copy/format alignment pairs to ``outputText2.txt``.

        Returns
        -------
        int
            0 if any of the expected outputs were generated; otherwise 1.
        """
        events: List[str] = []
        errors: List[str] = []
        pdf_titles: Dict[str, str] = {}

        alignment_txt = self._find_first_by_patterns(self.ALIGNMENT_PATTERNS)
        if alignment_txt is None:
            errors.append(
                "Missing TXT: pattern 'sbl-kpax*alignment.txt'."
            )
        else:
            kpax_graph = KpaxAlignmentGraph(
                input_filepath=alignment_txt, 
                gap=self.gap, 
                output_filepath=self.fig1_path)

            kpax_graph.run_analysis()
            if self.fig1_path.exists():
                pdf_titles[self.fig1_path.name] = "Alignment Graph"
                self._write_pdf_titles(pdf_titles)
                events.append(f"PDF titles written to {self.titles_path.name}")

        try:
            self.prepare_viewer_files()
            if self.viewer:
                events.append(f"Viewer files prepared for {self.viewer}")
        except Exception as e:
            errors.append(f"Failed to prepare viewer files: {e}")

        log_events, log_warns, log_extracted = self._parse_log()
        events.extend(log_events)
        errors.extend(log_warns)

        try:
            with open(self.text1_path, "w", encoding="utf-8") as f:
                if log_extracted:
                    f.write("\n".join(log_extracted))
                else:
                    f.write("No protein details and statistics sections found in log file.")
            events.append(f"Written log extract to {self.text1_path.name}")
        except Exception as e:
            errors.append(f"Failed to write {self.text1_path.name}: {e}")

        align_events, align_warns = self._copy_alignment_file()
        events.extend(align_events)
        errors.extend(align_warns)

        self._write_summary(events, errors)

        # Exit code: success if at least one output was generated
        any_success = (
            self.text1_path.exists() or 
            self.text2_path.exists() or 
            self.fig1_path.exists()
        )
        return 0 if any_success else 1

    def _write_summary(self, events: List[str], issues: List[str]) -> None:
        """Write a summary file for debugging purposes."""
        ts = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
        summary_path = self.post_dir / "analysis_summary.txt"
        
        lines: List[str] = []
        lines.append("KPAX Post-Analysis Summary")
        lines.append("--------------------------")
        lines.append(f"Timestamp: {ts}")
        lines.append(f"Output dir: {self.output_dir}")
        lines.append(f"Post dir:   {self.post_dir}")
        lines.append("")

        if events:
            lines.append("Events:")
            for e in events:
                lines.append(f"  - {e}")
            lines.append("")

        if issues:
            lines.append("Warnings/Errors:")
            for e in issues:
                lines.append(f"  - {e}")
            lines.append("")

        # File status
        lines.append("Generated Files:")
        lines.append(
            f"  - {self.text1_path.name} {'✓' if self.text1_path.exists() else '✗'}"
        )
        lines.append(
            f"  - {self.text2_path.name} {'✓' if self.text2_path.exists() else '✗'}"
        )
        lines.append(
            f"  - {self.fig1_path.name} {'✓' if self.fig1_path.exists() else '✗'}"
        )
        lines.append("")

        try:
            with open(summary_path, "w", encoding="utf-8") as f:
                f.write("\n".join(lines))
        except Exception as e:
            print(f"Failed to write summary '{summary_path}': {e}", file=sys.stderr)
