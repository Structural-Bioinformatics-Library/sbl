#!/usr/bin/env python3
"""MISA post-analysis for GUI-friendly outputs.

Overview
--------
Scans a Multiple Interface String Alignment (MISA) run directory for generated
HTML interface reports, copies them into the post directory under a stable
``outputHtml_*.html`` naming scheme, ensures the GUI-required placeholder
``outputText1.txt`` exists, and (optionally) prepares visualization viewer
files (VMD / PyMOL / NGL).

Key behaviors
-------------
* HTML discovery is recursive; files whose name contains
    ``string_alignment_interface_coloring`` are excluded.
* A placeholder ``outputText1.txt`` is written with a fixed iRMSD message (to
    be replaced once RMSD computation is implemented).
* Viewer generation (``--viewer vmd|pymol|ngl|chimerax``) relies on an interface
    selection ``-s pdbid-chain1-chain2`` to locate Intervor produced interface
    scripts in ``<output_dir>/input-data/intervor``.
* If ``-s`` is omitted an auto-selection heuristic picks the first matching
    interface script (preferring the extension appropriate for the requested
    viewer) and infers the selection tuple.
* The corresponding PDB file is expected at ``<output_dir>/pdb/<pdbid>.pdb``.
    That file is copied (if needed) to ``structure_1.pdb`` for viewer parity.
* NGL output is produced as ``1.json`` by parsing VMD interface graphics
    (triangles, cylinders, partner residue selections) mimicking the Intervor
    ABW atomic post-analysis logic.

Inputs (under --output-dir)
---------------------------
* All ``*.html`` files (recursively)
* (Optional) Intervor interface viewer scripts in
    ``input-data/intervor/sbl-intervor*.vmd`` / ``*.py`` (for visualization)

Outputs (written into --post-dir)
---------------------------------
* ``outputHtml_*.html`` – copied HTML interface files (deduplicated)
* ``outputText1.txt`` – placeholder iRMSD text
* Optional viewer assets when ``--viewer`` is set:
    - ``1.vmd`` (VMD) / ``1.py`` (PyMOL) / ``1.json`` (NGL) plus ``structure_1.pdb``

Example usage
-------------
Explicit selection:
        python misa_plugin_post_analysis.py -d /path/to/output -p /path/to/post \
                --viewer vmd -s 1abc-A-B

Auto-selection (no -s provided):
        python misa_plugin_post_analysis.py -d /path/to/output -p /path/to/post \
                --viewer ngl

TODO
----
* Fix upstream alignment bug in the executable pipeline.
* Implement actual RMSD/iRMSD result production (currently placeholder text).
"""

import argparse
import shutil
import sys
import json
import re
import shlex
from typing import Dict
from pathlib import Path
from typing import List, Tuple, Optional

from vmd_to_chimerax import convert_post_dir  # Core/Molecular_viewers: VMD scene -> ChimeraX script


class MisaPostAnalyzer:
    """Copy MISA HTML outputs and ensure the placeholder text file exists.

    Responsibilities
    ----------------
    - Discover all HTML files under ``output_dir`` (recursively).
    - Copy them into ``post_dir`` as ``outputHtml_*.html`` with deduplicated names.
    - Create the placeholder ``outputText1.txt`` required by the GUI.

    Attributes
    ----------
    output_dir : Path
        Root directory containing MISA outputs to scan.
    post_dir : Path
        Destination directory for generated artifacts.
    placeholder_path : Path
        Path to ``outputText1.txt``.
    viewer : str | None
        Optional viewer type requested by CLI (``vmd``, ``pymol``, ``ngl``, ``chimerax``).
        Currently unused (no-op stubs provided for completeness).
    """

    PLACEHOLDER_TEXT = "This will be replaced by the iRMSD"

    def __init__(self, output_dir: Path, post_dir: Path, viewer: Optional[str] = None, selection: Optional[str] = None) -> None:
        """Initialize analyzer with input/output directories and options.

        Parameters
        ----------
        output_dir : Path
            Directory containing MISA run outputs.
        post_dir : Path
            Directory where post-analysis artifacts will be written.
        viewer : str | None, default=None
            Optional viewer type to prepare assets for.
        selection : str | None, default=None
            Optional interface selection in the form ``pdbid-chain1-chain2`` used
            to locate Intervor interface viewer files under
            ``<output_dir>/input-data/intervor``.
        """
        self.output_dir = output_dir
        self.post_dir = post_dir
        self.post_dir.mkdir(parents=True, exist_ok=True)

        self.placeholder_path = self.post_dir / "outputText1.txt"
        # Optional viewer + selection (pdbid-chain1-chain2) used to locate intervor viewer files
        self.viewer = viewer.lower() if viewer else None
        self.selection = selection
        self.available_selections: List[str] = []

    # ---------------------------
    # Helpers
    # ---------------------------
    def _find_html_files(self) -> List[Path]:
        """Find HTML files under ``output_dir`` recursively, excluding
        filenames containing ``string_alignment_interface_coloring``.

        Returns
        -------
        list[Path]
            Sorted list of HTML files by relative path for stable ordering.
        """
        results: List[Path] = []
        try:
            for p in self.output_dir.rglob("*.html"):
                if not p.is_file():
                    continue
                # Exclude any HTML whose filename contains the substring
                if "string_alignment_interface_coloring" in p.name:
                    continue
                if p.name.startswith("outputHtml_"):
                    continue
                if any(part in {".tkinterweb_html", ".tkinterweb_assets"} for part in p.parts):
                    continue
                results.append(p)
        except Exception:
            return []
        # Sort by relative path for stable ordering
        return sorted(results, key=lambda x: str(x.relative_to(self.output_dir)))

    def _unique_dest(self, name: str) -> Path:
        """Produce a non-colliding destination path in ``post_dir``.

        If ``name`` already exists in ``post_dir``, a numeric suffix is appended
        before the extension (e.g., ``file.html`` -> ``file_1.html``).

        Parameters
        ----------
        name : str
            Desired destination filename.

        Returns
        -------
        Path
            A path that does not currently exist in ``post_dir``.
        """
        base = Path(name).stem
        ext = Path(name).suffix
        candidate = self.post_dir / name
        i = 1
        while candidate.exists():
            candidate = self.post_dir / f"{base}_{i}{ext}"
            i += 1
        return candidate

    def _copy_html_files(self) -> Tuple[int, List[str], List[str]]:
        """Copy discovered HTML files into ``post_dir`` with safe names.

        The directory structure is flattened. If multiple files share the same
        base name, numeric suffixes are appended to avoid overwriting.

        Returns
        -------
        tuple[int, list[str], list[str]]
            ``(count, events, errors)`` where ``count`` is the number of files copied.
        """
        events: List[str] = []
        errors: List[str] = []
        htmls = self._find_html_files()
        copied = 0

        for src in htmls:
            # Rename with prefix 'outputHtml_' while preserving original base name and extension
            dest_name = f"outputHtml_{src.stem}{src.suffix}"
            dest = self._unique_dest(dest_name)
            try:
                shutil.copy2(src, dest)
                events.append(f"Copied {src.relative_to(self.output_dir)} -> {dest.name}")
                copied += 1
            except Exception as e:
                errors.append(f"Failed to copy {src}: {e}")

        if copied == 0:
            events.append("No HTML files found to copy.")

        return copied, events, errors

    def _write_placeholder(self) -> Tuple[bool, str]:
        """Create the required ``outputText1.txt`` placeholder.

        Returns
        -------
        tuple[bool, str]
            ``(ok, message)`` describing the outcome.
        """
        try:
            self.placeholder_path.write_text(self.PLACEHOLDER_TEXT + "\n", encoding="utf-8")
            return True, f"Wrote placeholder: {self.placeholder_path.name}"
        except Exception as e:
            return False, f"Failed to write placeholder file: {e}"

    def _validate_selection(self) -> Optional[tuple]:
        """Parse and validate selection ``pdbid-chain1-chain2``.

        Returns
        -------
        tuple | None
            (pdbid, chain1, chain2) if valid else None.
        """
        if not self.selection:
            return None
        parts = self.selection.strip().rsplit('-', 2)
        if len(parts) != 3:
            return None
        pdbid, c1, c2 = parts
        if not pdbid or not c1 or not c2:
            return None
        return pdbid, c1, c2

    def _intervor_base_dir(self) -> Path:
        return self.output_dir / 'input-data' / 'intervor'

    def _find_pdb_source(self, pdbid: str) -> Optional[Path]:
        """Find the selected PDB in output_dir/pdb."""
        pdb_dir = self.output_dir / 'pdb'
        exact = pdb_dir / f"{pdbid}.pdb"
        if exact.exists():
            return exact
        if not pdb_dir.exists():
            return None
        token = pdbid.lower()
        matches = sorted(
            p for p in pdb_dir.glob("*.pdb")
            if token in p.stem.lower()
        )
        return matches[0] if matches else None

    def _find_interface_file(self, pdbid: str, c1: str, c2: str, ext: str) -> Optional[Path]:
        """Locate an interface viewer file (.vmd or .py) matching chains in either order."""
        base = self._intervor_base_dir()
        if not base.exists():
            return None
        patterns = [
            f"sbl-intervor-ABW-atomic*f_{pdbid}*_P_{c1}__P_{c2}_*.{ext}",
            f"sbl-intervor-ABW-atomic*f_{pdbid}*_P_{c2}__P_{c1}_*.{ext}",
        ]
        for pat in patterns:
            matches = list(base.glob(pat))
            if matches:
                return matches[0]
        return None

    def _copy_pdb_for_selection(self, pdbid: str) -> Optional[Path]:
        """Attempt to copy a PDB file containing pdbid into post_dir as structure_1.pdb."""
        base = self._intervor_base_dir()
        if not base.exists():
            return None
        # Search for any pdb containing the pdbid token
        for p in base.rglob('*.pdb'):
            if pdbid.lower() in p.name.lower():
                dest = self.post_dir / 'structure_1.pdb'
                try:
                    if p.resolve() != dest.resolve():
                        shutil.copy2(p, dest)
                    return dest
                except Exception:
                    return None
        return None

    # --- Intervor-style visualization logic (mirroring intervor_abw_atomic_plugin_post_analysis.py) ---
    @staticmethod
    def _tcl_braced(value: str) -> str:
        """Return a Tcl braced string with literal braces/backslashes escaped."""
        return "{" + value.replace("\\", "\\\\").replace("}", "\\}") + "}"

    @staticmethod
    def _reuse_preloaded_molecule_for_first_vmd_block(lines: List[str]) -> List[str]:
        """Drop the first Intervor loader so graphics reuse the plugin-loaded PDB."""
        if len(lines) < 7:
            return lines
        header = [line.strip() for line in lines[:7]]
        expected = [
            "graphics top color 7",
            "lassign [molinfo top get filename] fname",
            "mol new $fname",
            "set mol1 [molinfo top]",
            "set molid(1) $mol1",
        ]
        if (
            header[:5] == expected
            and header[5].startswith("mol rename top ")
            and header[6] == "mol modselect 0 top  none"
        ):
            return lines[7:]
        return lines

    def extract_pdb_file_from_log(self) -> Optional[str]:
        """Extract a PDB path from intervor logs (searches both root and intervor base)."""
        search_dirs = [self.output_dir, self._intervor_base_dir()]
        log_candidates: List[Path] = []
        for d in search_dirs:
            if d.exists():
                log_candidates.extend(d.glob("*__log.txt"))
        for log_file in log_candidates:
            try:
                with open(log_file, "r", encoding="utf-8", errors="ignore") as f:
                    for line in f:
                        if "sbl-intervor" in line and ("-f" in line or "--filename" in line):
                            tokens = shlex.split(line)
                            for i, token in enumerate(tokens):
                                if token in ("-f", "--filename") and i + 1 < len(tokens):
                                    return tokens[i + 1]
            except Exception:
                continue
        return None

    def _filter_candidates_by_selection(self, files: List[Path]) -> List[Path]:
        if not self.selection:
            return files
        sel = self._validate_selection()
        if not sel:
            return files
        pdbid, c1, c2 = sel
        patt1 = re.compile(fr"f_{re.escape(pdbid)}.*_P_{c1}__P_{c2}_", re.IGNORECASE)
        patt2 = re.compile(fr"f_{re.escape(pdbid)}.*_P_{c2}__P_{c1}_", re.IGNORECASE)
        filtered = [f for f in files if patt1.search(f.name) or patt2.search(f.name)]
        return filtered or files

    def prepare_vmd_visualization(self, pdb_file: str):
        vmd_base = self._intervor_base_dir()
        if not vmd_base.exists():
            print("Intervor directory not found; skipping VMD viewer")
            return
        vmd_files = list(vmd_base.glob("sbl-intervor*.vmd"))
        vmd_files = self._filter_candidates_by_selection(vmd_files)
        if not vmd_files:
            print("No VMD intervor file found")
            return
        vmd_source = vmd_files[0]
        vmd_dest = self.post_dir / "1.vmd"
        try:
            with open(vmd_source, "r", encoding="utf-8", errors="ignore") as f:
                lines = f.readlines()
            lines = self._reuse_preloaded_molecule_for_first_vmd_block(lines)
            pdb_tcl = self._tcl_braced(pdb_file)
            new_lines = [
                "# Load protein structure\n",
                f"set sbl_plugin_pdb_file {pdb_tcl}\n",
                "mol load pdb $sbl_plugin_pdb_file\n",
                "set mol1 [molinfo top]\n",
                "set molid(1) $mol1\n",
                "\n",
                "# Set graphics color\n",
                "graphics top color 7\n",
                "\n",
                "# Display protein structure\n",
                "mol modselect 0 top protein\n",
                "mol modstyle 0 top NewCartoon 0.300000 10.000000 4.100000 0\n",
                "\n",
                "# Add additional representation for interface atoms with chain coloring\n",
                "mol addrep top\n",
                "mol modselect 1 top protein\n",
                "mol modstyle 1 top Licorice 0.300000 12.000000 12.000000\n",
                "\n",
                "# Load interface visualization\n",
            ]
            new_lines.extend(lines)
            new_lines.extend([
                "\n# Set display preferences\n",
                "color Display Background white\n",
                "display projection orthographic\n",
                "display depthcue off\n",
                "axes location off\n",
                "\n# Center and orient the molecule\n",
                "display resetview\n",
            ])
            with open(vmd_dest, "w", encoding="utf-8") as f:
                f.writelines(new_lines)
            print(f"VMD visualization file created: {vmd_dest}")
        except Exception as e:
            print(f"Error preparing VMD visualization: {e}")

    def prepare_pymol_visualization(self, pdb_file: str):
        py_base = self._intervor_base_dir()
        if not py_base.exists():
            print("Intervor directory not found; skipping PyMOL viewer")
            return
        py_files = [p for p in py_base.glob("sbl-intervor*.py") if not p.name.endswith("_chimerax.py")]
        py_files = self._filter_candidates_by_selection(py_files)
        if not py_files:
            print("No PyMOL intervor file found")
            return
        py_source = py_files[0]
        py_dest = self.post_dir / "1.py"
        try:
            with open(py_source, "r", encoding="utf-8", errors="ignore") as f:
                src_lines = f.readlines()
            new_lines: List[str] = []
            inserted_loader = False
            for line in src_lines:
                new_lines.append(line)
                if (not inserted_loader) and ("from pymol import cmd" in line):
                    inserted_loader = True
                    new_lines.append(f"cmd.load('{pdb_file}')\n")
                    new_lines.append("try:\n")
                    new_lines.append("    cmd.show('cartoon')\n")
                    new_lines.append("except Exception:\n")
                    new_lines.append("    pass\n")
                    new_lines.append("cmd.bg_color('white')\n")

            if_cgo_re = re.compile(r'^\s*if\s+cgolist\s*:\s*$')
            load_cgo_re = re.compile(r"^\s*cmd\.load_cgo\(\s*cgolist\s*,\s*['\"](?P<name>[^'\"]+)['\"],\s*\d+\s*\)\s*$")

            def is_partner_like(name: str) -> bool:
                if 'Interface' in name:
                    return False
                return ('Partner_' in name) or ('Mediator_' in name)

            processed: List[str] = []
            i = 0
            n = len(new_lines)
            while i < n:
                line = new_lines[i]
                if if_cgo_re.match(line) and (i + 1) < n:
                    m = load_cgo_re.match(new_lines[i + 1])
                    if m:
                        name = m.group("name")
                        if is_partner_like(name):
                            j = i + 2
                            if j < n and new_lines[j].strip().startswith("cgolist") and "=" in new_lines[j]:
                                j += 1
                            processed.append(f"# Build molecular object from accumulated selection for '{name}' (fallback to CGO if empty)\n")
                            processed.append(f"obj_name = '{name}'\n")
                            processed.append("try:\n")
                            processed.append("    _have_sel = ('selection' in globals() or 'selection' in locals()) and bool(selection)\n")
                            processed.append("    _made = False\n")
                            processed.append("    if _have_sel:\n")
                            processed.append("        cmd.select('tmp_sel', selection)\n")
                            processed.append("        if cmd.count_atoms('tmp_sel') > 0:\n")
                            processed.append("            cmd.create(obj_name, 'tmp_sel')\n")
                            processed.append("            _made = (cmd.count_atoms(obj_name) > 0)\n")
                            processed.append("        cmd.delete('tmp_sel')\n")
                            processed.append("    if not _made:\n")
                            processed.append(f"        try: cmd.load_cgo(cgolist, '{name}', 1)\n")
                            processed.append("        except Exception: pass\n")
                            processed.append("    if _have_sel:\n")
                            processed.append("        del selection\n")
                            processed.append("except Exception as _e:\n")
                            processed.append(f"    print(f'PyMOL partner build warning ({name}): {{_e}}')\n")
                            processed.append("cgolist = []\n")
                            i = j
                            continue
                processed.append(line)
                i += 1
            processed = [re.sub(r'(["\'])AW_BW_', r"\1AW-BW_", line) for line in processed]
            with open(py_dest, "w", encoding="utf-8") as f:
                f.writelines(processed)
            print(f"PyMOL visualization file created: {py_dest}")
        except Exception as e:
            print(f"Error preparing PyMOL visualization: {e}")

    def prepare_chimerax_visualization(self, pdb_file: str):
        """Write post/1_chimerax.py from post/1.vmd: the ChimeraX plugin shows the scene of the VMD plugin: the VMD script is written as for the VMD
        viewer, then converted (see vmd_to_chimerax; each VMD molecule becomes a ChimeraX model).
        Open it in ChimeraX with: open 1_chimerax.py
        """
        self.prepare_vmd_visualization(pdb_file)
        out = convert_post_dir(self.post_dir)
        if out:
            print(f"ChimeraX script created: {out}")

    def _parse_vmd_to_ngl_json(self, vmd_path: Path, json_out: Path, pdb_file: str):
        # Build new viewer schema without graphics; derive selections from VMD object/fragment lines
        import os
        def norm_obj(name: str) -> str:
            return name.replace("AW_BW", "AW-BW")
        selections_map: Dict[str, Dict[str, set]] = {}
        ren_top_re = re.compile(r"^\s*mol\s+rename\s+top\s+\{([^}]+)\}")
        frag_re = re.compile(r"\(chain\s+([A-Za-z0-9])\s+and\s+resid\s+(\d+)\s+and\s+name\s+[A-Za-z0-9]+\)")
        current_obj: Optional[str] = None
        try:
            with open(vmd_path, "r", encoding="utf-8", errors="ignore") as f:
                for raw in f:
                    line = raw.strip()
                    m_ren = ren_top_re.match(line)
                    if m_ren:
                        current_obj = norm_obj(m_ren.group(1))
                        continue
                    if current_obj and ("Partner_" in current_obj or "Mediator_" in current_obj or "Interface" in current_obj):
                        for sm in frag_re.finditer(line):
                            chain = sm.group(1)
                            resid = int(sm.group(2))
                            selections_map.setdefault(current_obj, {}).setdefault(chain, set()).add(resid)
        except Exception as e:
            print(f"Error parsing VMD for selections: {e}")

        def to_ngl_residue_list(resids: List[int]) -> str:
            if not resids:
                return ""
            resids = sorted(resids)
            parts: List[str] = []
            start = prev = resids[0]
            for r in resids[1:]:
                if r == prev + 1:
                    prev = r
                    continue
                parts.append(str(start) if start == prev else f"{start}-{prev}")
                start = prev = r
            parts.append(str(start) if start == prev else f"{start}-{prev}")
            return " or ".join(parts)

        # Structure descriptor
        pdb_basename = os.path.basename(pdb_file)
        pdb_stem = os.path.splitext(pdb_basename)[0]
        struct_name = re.sub(r"^TMP_?", "", pdb_stem, flags=re.IGNORECASE).upper()
        structures_desc = [{
            "name": struct_name,
            "file": pdb_basename,
            "rep": "cartoon",
            "selection": "protein",
            "opacity": 0.8,
            "visible": True
        }]

        # Selection descriptors
        selections_desc: List[Dict[str, object]] = []
        for obj, chains in selections_map.items():
            parts_expr: List[str] = []
            for chain_id in sorted(chains.keys()):
                residue_list = to_ngl_residue_list(list(chains[chain_id]))
                if residue_list:
                    parts_expr.append(f":{chain_id} and ({residue_list})")
            if parts_expr:
                selections_desc.append({
                    "name": obj,
                    "structure": struct_name,
                    "selection": " or ".join(parts_expr),
                    "rep": "spacefill",
                    "opacity": 1.0,
                })

        payload = {
            "structures": structures_desc,
            "selections": selections_desc,
            "preferences": {"chainsVisibleByDefault": False},
        }
        try:
            with open(json_out, "w", encoding="utf-8") as out:
                json.dump(payload, out, indent=2)
            print(f"NGL 1.json created: {json_out}")
        except Exception as e:
            print(f"Error writing 1.json: {e}")

    def prepare_ngl_visualization(self, pdb_file: str):
        base = self._intervor_base_dir()
        if not base.exists():
            print("Intervor directory not found; skipping NGL viewer")
            return
        try:
            self.post_dir.mkdir(parents=True, exist_ok=True)
            pdb_src = Path(pdb_file)
            # Copy PDB under its basename for the new viewer
            pdb_dst = self.post_dir / pdb_src.name
            try:
                if pdb_src.resolve() != pdb_dst.resolve():
                    if not pdb_dst.exists():
                        shutil.copyfile(pdb_src, pdb_dst)
            except Exception as e:
                print(f"Warning: failed to copy PDB to {pdb_dst}: {e}")
            # Remove legacy JSONs if present
            for legacy in ("structures.json", "selections.json", "graphics.json"):
                lp = self.post_dir / legacy
                try:
                    if lp.exists():
                        lp.unlink()
                except Exception:
                    pass
            vmd_candidates = sorted(base.glob("sbl-intervor*interfaces.vmd")) or sorted(base.glob("sbl-intervor*.vmd"))
            vmd_candidates = self._filter_candidates_by_selection(vmd_candidates)
            if not vmd_candidates:
                # Write minimal 1.json with only the structure
                try:
                    pdb_basename = pdb_dst.name if pdb_dst.exists() else pdb_src.name
                    stem = Path(pdb_basename).stem
                    struct_name = re.sub(r"^TMP_?", "", stem, flags=re.IGNORECASE).upper()
                    payload = {
                        "structures": [{
                            "name": struct_name,
                            "file": pdb_basename,
                            "rep": "cartoon",
                            "selection": "protein",
                            "opacity": 0.8,
                            "visible": True,
                        }],
                        "selections": [],
                        "preferences": {"chainsVisibleByDefault": False},
                    }
                    with open(self.post_dir / "1.json", "w", encoding="utf-8") as f:
                        json.dump(payload, f, indent=2)
                    print("No intervor VMD found; wrote minimal 1.json")
                except Exception as e:
                    print(f"Error writing minimal 1.json: {e}")
                return
            vmd_src = vmd_candidates[0]
            json_out = self.post_dir / "1.json"
            self._parse_vmd_to_ngl_json(vmd_src, json_out, str(pdb_dst if pdb_dst.exists() else pdb_src))
            viewer_html = Path(__file__).resolve().parents[1] / "plugins/step3_generated_code/web/ngl_viewer/ngl_viewer.html"
            viewer_dir = viewer_html.parent
            print(f"NGL viewer dir: {viewer_dir}")
            print("NGL viewer (hosted) at:", viewer_html)
            print("Data also available in:", self.post_dir)
        except Exception as e:
            print(f"Error preparing NGL visualization: {e}")

    def prepare_viewer_files(self):
        """Prepare visualization files using PDB derived from ``-s`` selection.

        For MISA the PDB is not parsed from logs; instead, given a selection
        ``pdbid-chain1-chain2`` we expect a PDB at:

            <output_dir>/pdb/<pdbid>.pdb

        If the selection is missing we attempt auto-selection (from interface
        viewer files) to infer ``pdbid``. If the expected PDB file does not
        exist the viewer preparation is skipped with a warning.
        """
        if not self.viewer:
            return
        if not self.selection:
            self._auto_select_from_files(preferred_ext='vmd')
        sel = self._validate_selection()
        if not sel:
            print("No valid selection (-s) available; cannot prepare viewer files")
            return
        pdbid, _, _ = sel
        pdb_source = self._find_pdb_source(pdbid)
        if pdb_source is None:
            expected = self.output_dir / 'pdb' / f'{pdbid}.pdb'
            print(f"Expected PDB file not found for selection: {expected}")
            return
        structure_copy = self.post_dir / 'structure_1.pdb'
        try:
            if pdb_source.resolve() != structure_copy.resolve():
                shutil.copyfile(pdb_source, structure_copy)
        except Exception as e:
            print(f"Warning: failed to copy PDB to {structure_copy}: {e}")
        pdb_file = str(pdb_source.resolve())
        print(f"Preparing visualization files for {self.viewer} viewer using PDB {pdb_source.name}...")
        if self.viewer == 'vmd':
            self.prepare_vmd_visualization(pdb_file)
        elif self.viewer == 'pymol':
            self.prepare_pymol_visualization(pdb_file)
        elif self.viewer == 'ngl':
            self.prepare_ngl_visualization(pdb_file)
        elif self.viewer == 'chimerax':
            self.prepare_chimerax_visualization(pdb_file)
        else:
            print(f"Viewer {self.viewer} not yet supported for MISA analysis")

    def _auto_select_from_files(self, preferred_ext: str) -> None:
        """Derive a selection automatically from available interface viewer files.

        Parameters
        ----------
        preferred_ext : str
            Extension to prioritize (``vmd`` or ``py``). If no file with this
            extension exists, the other supported extension is tried.
        """
        if self.selection:
            return
        base = self._intervor_base_dir()
        if not base.exists():
            return
        exts = [preferred_ext]
        alt = 'py' if preferred_ext == 'vmd' else 'vmd'
        if alt not in exts:
            exts.append(alt)
        pattern_regex = re.compile(
            r"sbl-intervor-ABW-atomic.*?f_(.+?)__P_([A-Za-z0-9])__P_([A-Za-z0-9])_",
            re.IGNORECASE,
        )
        candidates: List[tuple[str,str,str,str]] = []  # (path, pdbid, c1, c2)
        for ext in exts:
            for f in sorted(base.rglob(f"*.{ext}")):
                m = pattern_regex.search(f.name)
                if m:
                    pdbid, c1, c2 = m.group(1), m.group(2), m.group(3)
                    candidates.append((str(f), pdbid, c1, c2))
            if candidates:
                break
        if candidates:
            # Pick first deterministic
            _, pdbid, c1, c2 = candidates[0]
            self.selection = f"{pdbid}-{c1}-{c2}"
            print(f"Auto-selected interface: {self.selection}")
            
            self.available_selections = [f"{pdbid}-{c1}-{c2}" for _, pdbid, c1, c2 in candidates]
        else:
            print("No interface viewer files found for auto-selection")
        # If still none, leave selection unset

    # ---------------------------
    # Main workflow
    # ---------------------------
    def run(self) -> int:
        """Execute the MISA post-analysis workflow.

        Steps
        -----
        1. Copy HTML files to ``post_dir`` using the ``outputHtml_*.html`` scheme.
        2. Write the ``outputText1.txt`` placeholder.
        3. If ``--viewer`` supplied, attempt to generate viewer assets (VMD, PyMOL, or NGL) using
            ``-s/--selection`` (pdbid-chain1-chain2) to locate an Intervor interface file.

        Returns
        -------
        int
            0 if the placeholder exists at the end; otherwise 1.
        """
        events: List[str] = []
        errors: List[str] = []

        n, ev, er = self._copy_html_files()
        events.extend(ev)
        errors.extend(er)

        ok_p, msg_p = self._write_placeholder()
        (events if ok_p else errors).append(msg_p)

        if self.viewer:
            # Use intervor-style viewer preparation
            self.prepare_viewer_files()

        if events:
            print("Events:")
            for e in events:
                print(f"  - {e}")
        if errors:
            print("Errors:")
            for e in errors:
                print(f"  - {e}")

        success = self.placeholder_path.exists()
        return 0 if success else 1


def parse_args() -> argparse.Namespace:
    """Parse command-line arguments for MISA post-analysis."""
    parser = argparse.ArgumentParser(
        description="MISA post-analysis: copy generated HTML files and create placeholder text."
    )
    parser.add_argument(
        "-d", "--output-dir", required=True, help="Directory containing run outputs"
    )
    parser.add_argument(
        "-p", "--post-dir", required=True, help="Directory to store post-analysis outputs"
    )
    parser.add_argument(
        "--viewer", choices=["vmd", "pymol", "ngl", "chimerax"], help="Viewer type to prepare assets for"
    )
    parser.add_argument(
        "-s", "--selection", help="Interface selection (pdbid-chain1-chain2) to pick intervor viewer file"
    )
    return parser.parse_args()


def main() -> int:
    """CLI entrypoint for MISA post-analysis.

    Returns
    -------
    int
        Process exit code: 0 on success, 1 on failure.
    """
    args = parse_args()
    out_dir = Path(args.output_dir).resolve()
    post_dir = Path(args.post_dir).resolve()

    if not out_dir.exists():
        print(f"Error: Output directory does not exist: {out_dir}", file=sys.stderr)
        return 1

    analyzer = MisaPostAnalyzer(out_dir, post_dir, viewer=getattr(args, "viewer", None), selection=getattr(args, "selection", None))
    rc = analyzer.run()
    if rc == 0:
        print(f"Post-analysis complete. Files saved to: {post_dir}")
    else:
        print("Post-analysis finished with issues. Check output for details.", file=sys.stderr)
    return rc


if __name__ == "__main__":
    sys.exit(main())
