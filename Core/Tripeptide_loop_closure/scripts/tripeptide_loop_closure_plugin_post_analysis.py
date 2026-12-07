#!/usr/bin/env python3
"""Tripeptide loop closure post-analysis for GUI outputs.

Overview
--------
This script scans a tripeptide loop closure run directory for solution structures,
counts them, generates a summary text file, and optionally prepares viewer assets
(VMD, PyMOL, NGL, ChimeraX) for visualization of specific or all solutions.

Inputs scanned (under --output-dir)
-----------------------------------
- Solution PDB files: ``*-solution-[k].pdb`` where k is the solution index starting from 1

Outputs (written into --post-dir)
---------------------------------
- ``outputText1.txt``: summary of how many solutions were found
- Optional viewer files when requested via ``--viewer``

Example
-------
python tripeptide_loop_closure_plugin_post_analysis.py -d /path/to/output -p /path/to/post
python tripeptide_loop_closure_plugin_post_analysis.py -d /path/to/output -p /path/to/post -s 3 --viewer vmd
python tripeptide_loop_closure_plugin_post_analysis.py -d /path/to/output -p /path/to/post -s 0 --viewer ngl
"""

import argparse
import json
import re
import shutil
import sys
import warnings
from pathlib import Path
from typing import Dict, List, Optional, Tuple

from vmd_to_chimerax import convert_post_dir  # Core/Molecular_viewers: VMD scene -> ChimeraX script
from datetime import datetime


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


class TripeptideLoopClosurePostAnalyzer:
    """Locate tripeptide loop closure solutions and prepare GUI-compatible outputs.

    Responsibilities
    ----------------
    - Discover solution PDB files matching pattern ``*-solution-[k].pdb``.
    - Generate summary text file ``outputText1.txt`` with solution count.
    - Optionally prepare viewer assets for VMD, PyMOL, or NGL.

    Attributes
    ----------
    output_dir : Path
        Root directory to search for solution PDB files.
    post_dir : Path
        Destination directory for generated artifacts.
    text_path : Path
        Path to ``outputText1.txt``.
    solution_index : int | None
        Optional solution index (1-based) to visualize; 0 means all solutions; None means all.
    viewer : str | None
        Optional viewer type: ``vmd``, ``pymol``, or ``ngl``.
    solution_files : list[Path]
        List of discovered solution PDB files, sorted by solution index.
    """

    SOLUTION_PATTERN = "*-solution-*.pdb"

    def __init__(self, output_dir: Path, post_dir: Path, solution_index: Optional[int] = None, viewer: Optional[str] = None) -> None:
        """Initialize analyzer with search/output directories and options.

        Parameters
        ----------
        output_dir : Path
            Directory containing tripeptide loop closure run outputs.
        post_dir : Path
            Directory where post-analysis artifacts will be written.
        solution_index : int | None, default=None
            Optional solution index to visualize (1-based); 0 means all solutions; None defaults to 0.
        viewer : str | None, default=None
            Optional viewer type to prepare assets for: ``vmd``, ``pymol``, ``ngl``, ``chimerax``.
        """
        self.output_dir = output_dir
        self.post_dir = post_dir
        self.post_dir.mkdir(parents=True, exist_ok=True)

        self.text_path = self.post_dir / "outputText1.txt"
        
        self.solution_index = solution_index if solution_index is not None else 0  # Default to 0 (all solutions)
        self.viewer = viewer.lower() if viewer else None
        self.solution_files: List[Path] = []
        # Extracted from sbl_command.txt
        self.input_pdb: Optional[Path] = None
        self.chains: List[str] = []

    # ---------------------------
    # Command parsing utilities
    # ---------------------------
    def _parse_command_file(self) -> Tuple[bool, str]:
        """Parse sbl_command.txt to extract input PDB path and selected chains.

        Looks for a file named ``sbl_command.txt`` under ``output_dir`` and extracts:
        - ``--filename <pdb_path>``
        - ``--load-chains <chains>`` where chains may be a single letter (e.g., A) or multiple (e.g., AB)

        Returns
        -------
        tuple[bool, str]
            (ok, message) indicating outcome.
        """
        try:
            cmd_file = self.output_dir / "sbl_command.txt"
            if not cmd_file.exists():
                return False, f"Command file not found: {cmd_file}"

            text = cmd_file.read_text(encoding="utf-8", errors="ignore")
            # Extract --filename path
            m_file = re.search(r"--filename\s+([^\s]+)", text)
            if m_file:
                pdb_path = m_file.group(1).strip().strip('"\'')
                try:
                    self.input_pdb = Path(pdb_path).resolve()
                except Exception:
                    self.input_pdb = Path(pdb_path)

            # Extract --load-chains value (letters)
            m_chain = re.search(r"--load-chains\s+([A-Za-z]+)", text)
            if not m_chain:
                m_chain = re.search(r"-load-chains\s+([A-Za-z]+)", text)
            if m_chain:
                chain_str = m_chain.group(1).strip()
                self.chains = [c for c in chain_str if c.isalpha()]

            if self.input_pdb or self.chains:
                return True, f"Parsed command: pdb={self.input_pdb}, chains={''.join(self.chains) or '-'}"
            return False, "No --filename or --load-chains found in command"
        except Exception as e:
            return False, f"Error parsing command file: {e}"

    def _vmd_chain_selection(self) -> str:
        """Build a VMD atom selection string for the selected chains."""
        if not self.chains:
            return "all"
        # VMD selection supports: chain A B C
        return "chain " + " ".join(self.chains)

    def _pymol_chain_selection(self) -> str:
        """Build a PyMOL selection string for the selected chains."""
        if not self.chains:
            return "all"
        # PyMOL selection supports: chain A+B+C
        return "chain " + "+".join(self.chains)

    def _ngl_chain_selection(self) -> str:
        """Build an NGL selection string for the selected chains."""
        if not self.chains:
            return "all"
        # NGL selection: chain A or chain B
        return " or ".join([f"chain {c}" for c in self.chains])

    def _discover_solution_files(self) -> Tuple[bool, str]:
        """Find all solution PDB files and sort them by solution index.

        Returns
        -------
        tuple[bool, str]
            ``(ok, message)`` indicating whether discovery succeeded.
        """
        try:
            # Find only files directly under output_dir (non-recursive)
            candidates = [
                p for p in self.output_dir.glob(self.SOLUTION_PATTERN)
                if p.is_file()
            ]
            
            # Extract solution index and sort
            solution_data = []
            pattern = re.compile(r'-solution-(\d+)\.pdb$')
            
            for pdb_file in candidates:
                match = pattern.search(pdb_file.name)
                if match:
                    index = int(match.group(1))
                    solution_data.append((index, pdb_file))
            
            # Sort by solution index
            solution_data.sort(key=lambda x: x[0])
            self.solution_files = [pdb_file for _, pdb_file in solution_data]
            
            return True, f"Found {len(self.solution_files)} solution files"
            
        except Exception as e:
            return False, f"Error discovering solution files: {e}"

    def _write_summary_text(self) -> Tuple[bool, str]:
        """Write summary text file with solution count and details.

        Returns
        -------
        tuple[bool, str]
            ``(ok, message)`` indicating whether writing succeeded.
        """
        try:
            num_solutions = len(self.solution_files)
            
            with open(self.text_path, 'w') as f:
                f.write("Tripeptide Loop Closure Analysis Results\n")
                f.write("=" * 45 + "\n\n")
                f.write(f"Number of solutions found: {num_solutions}\n\n")
                
                if num_solutions > 0:
                    f.write("Solution files:\n")
                    for i, pdb_file in enumerate(self.solution_files, 1):
                        f.write(f"  {i:2d}. {pdb_file.name}\n")
                    
                    f.write(f"\nVisualization settings:\n")
                    if self.solution_index == 0:
                        f.write("  - Displaying all solutions together\n")
                    else:
                        f.write(f"  - Displaying solution {self.solution_index}\n")
                    
                    if self.viewer:
                        f.write(f"  - Viewer: {self.viewer.upper()}\n")
                else:
                    f.write("No solutions were found in the output directory.\n")
                
                f.write(f"\nGenerated on: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}\n")
            
            return True, f"Summary written to {self.text_path}"
            
        except Exception as e:
            return False, f"Error writing summary text: {e}"

    def _get_solutions_to_visualize(self) -> List[Path]:
        """Get the list of solution files to visualize based on solution_index.

        Returns
        -------
        list[Path]
            List of PDB files to visualize.
        """
        if self.solution_index == 0:
            # All solutions
            return self.solution_files
        elif 1 <= self.solution_index <= len(self.solution_files):
            # Specific solution (convert to 0-based index)
            return [self.solution_files[self.solution_index - 1]]
        else:
            # Invalid index
            return []

    def _clear_previous_structures(self) -> None:
        """Remove any existing PDB files from the post directory to ensure clean visualization."""
        try:
            for pdb_file in self.post_dir.glob("*.pdb"):
                pdb_file.unlink()
            print(f"Cleared {len(list(self.post_dir.glob('*.pdb')))} previous PDB files from post directory")
        except Exception as e:
            print(f"Warning: Could not clear previous PDB files: {e}")

    def _local_structure(self) -> Optional[Path]:
        """Copy the input structure into the post directory (mmCIF converted to PDB).

        Returns the local file, or None if there is no input structure or the
        conversion failed.
        """
        if not (self.input_pdb and self.input_pdb.exists()):
            return None
        if self.input_pdb.suffix.lower() in (".cif", ".mmcif"):
            local_struct = self.post_dir / (self.input_pdb.stem + ".pdb")
            if not _convert_cif_to_pdb(self.input_pdb, local_struct):
                print(f"Warning: Failed to convert {self.input_pdb.name} to PDB", file=sys.stderr)
                return None
            return local_struct
        local_struct = self.post_dir / self.input_pdb.name
        if local_struct.resolve() != self.input_pdb.resolve():
            shutil.copy2(self.input_pdb, local_struct)
        return local_struct

    def _prepare_vmd_visualization(self) -> Tuple[bool, str]:
        """Create VMD script for visualizing selected solutions.

        Returns
        -------
        tuple[bool, str]
            ``(ok, message)`` describing the outcome.
        """
        solutions = self._get_solutions_to_visualize()
        if not solutions:
            return False, "No valid solutions to visualize"

        # Clear any previous PDB files first
        self._clear_previous_structures()

        vmd_script = self.post_dir / "1.vmd"
        
        try:
            with open(vmd_script, 'w') as f:
                f.write("# VMD script for tripeptide loop closure solutions\n")
                f.write("# Generated automatically\n\n")
                
                # Clear any existing molecules first
                f.write("# Clear any existing molecules\n")
                f.write("mol delete all\n\n")

                # Load full structure (selected chains) as backbone if available
                print(f"Preparing VMD visualization for input PDB: {self.input_pdb}")
                if self.input_pdb and self.input_pdb.exists():
                    local_struct = self._local_structure()
                    
                    if local_struct and local_struct.exists():
                        f.write("# Load full structure backbone for selected chains\n")
                        f.write(f"mol new \"{local_struct}\"\n")
                        f.write("mol rename top \"Structure\"\n")
                    f.write("mol delrep 0 top\n")
                    chain_sel = self._vmd_chain_selection()
                    f.write(f"mol selection {chain_sel} and backbone\n")
                    f.write("mol material Opaque\n")
                    f.write("mol addrep top\n")
                    f.write("mol modcolor 0 top ResID\n\n")
                
                # Load each solution
                for i, pdb_file in enumerate(solutions):
                    # Copy PDB to post directory
                    local_pdb = self.post_dir / pdb_file.name
                    shutil.copy2(pdb_file, local_pdb)
                    
                    absolute_path = local_pdb.resolve()
                    
                    f.write(f"# Load solution {i+1}\n")
                    f.write(f"mol new \"{absolute_path}\"\n")
                    f.write(f"mol rename top \"Solution_{i+1}\"\n")
                    
                    # Basic representation
                    f.write("mol delrep 0 top\n")
                    f.write("mol representation Licorice 0.1\n")
                    f.write("mol selection all\n")
                    f.write("mol material Opaque\n")
                    f.write("mol addrep top\n")
                    f.write("mol modcolor 0 top ResID\n\n")

                    # Add CPK for CA atoms on the solution
                    f.write("# CPK for CA atoms on solution\n")
                    f.write("mol representation CPK 0.7\n")
                    f.write("mol selection name CA\n")
                    f.write("mol addrep top\n")
                    f.write("mol modcolor 1 top ResID\n\n")
                
                f.write("color Display Background white\n")
                f.write("axes location off\n")
                f.write("display resetview\n")
                
            return True, f"VMD script written to {vmd_script}"
            
        except Exception as e:
            return False, f"Error preparing VMD visualization: {e}"

    def _prepare_pymol_visualization(self) -> Tuple[bool, str]:
        """Create PyMOL script for visualizing selected solutions.

        Returns
        -------
        tuple[bool, str]
            ``(ok, message)`` describing the outcome.
        """
        solutions = self._get_solutions_to_visualize()
        if not solutions:
            return False, "No valid solutions to visualize"

        self._clear_previous_structures()

        pymol_script = self.post_dir / "1.py"

        # helper to safely quote paths in the generated Python
        def _q(p):
            return repr(str(p))

        try:
            with open(pymol_script, 'w', encoding='utf-8') as f:
                f.write("# PyMOL script for tripeptide loop closure solutions\n")
                f.write("# Generated automatically\n\n")
                f.write("from pymol import cmd\n\n")

                # Clear any existing objects
                f.write("cmd.delete('all')\n\n")

                # Load full structure (selected chains) as cartoon backbone if available
                if self.input_pdb and self.input_pdb.exists():
                    local_struct = self._local_structure()
                    
                    if local_struct and local_struct.exists():
                        chain_sel = self._pymol_chain_selection()
                        f.write("# Load full structure backbone for selected chains\n")
                        f.write(f"cmd.load({_q(local_struct.resolve())}, 'structure')\n")
                        f.write("cmd.hide('everything', 'structure')\n")
                        f.write(f"cmd.show('lines', f'structure and {chain_sel}')\n")
                        # Color by residue index (residue identifier)
                        f.write(f"cmd.spectrum('resi', selection=f'structure and {chain_sel}')\n\n")

                # Load each solution
                for i, pdb_file in enumerate(solutions):
                    local_pdb = self.post_dir / pdb_file.name
                    shutil.copy2(pdb_file, local_pdb)
                    obj_name = f"solution_{i+1}"

                    f.write(f"# Load solution {i+1}\n")
                    f.write(f"cmd.load({_q(local_pdb.resolve())}, '{obj_name}')\n")
                    f.write(f"cmd.hide('everything', '{obj_name}')\n")
                    f.write(f"cmd.show('sticks', '{obj_name}')\n")
                    f.write(f"cmd.set('stick_radius', 0.1, '{obj_name}')\n")
                    # Color solution by residue index
                    f.write(f"cmd.spectrum('resi', selection='{obj_name}')\n")
                    # Add CPK spheres on CA atoms of solution
                    f.write(f"cmd.show('spheres', '{obj_name} and name CA')\n")
                    f.write(f"cmd.set('sphere_scale', 0.2, '{obj_name} and name CA')\n\n")

                # View / background
                f.write("cmd.orient('all')\n")
                f.write("cmd.bg_color('white')\n")

            return True, f"PyMOL script written to {pymol_script}"

        except Exception as e:
            return False, f"Error preparing PyMOL visualization: {e}"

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
        """Prepare NGL visualization assets for selected solutions using newest viewer schema.

        Writes a single ``1.json`` with:
          - structures: array of descriptors { file, name?, rep?, selection?, colorScheme?, color?, opacity?, visible? }
          - representations: additional representations applied after load
          - preferences: optional viewer preferences

        Returns
        -------
        tuple[bool, str]
            ``(ok, message)`` describing the outcome.
        """
        solutions = self._get_solutions_to_visualize()
        if not solutions:
            return False, "No valid solutions to visualize"

        # Clear any previous PDB files first
        self._clear_previous_structures()

        try:
            # Copy PDB files and build structure descriptors
            structures_desc: List[Dict] = []
            representations: List[Dict] = []

            # Include full structure first if available
            if self.input_pdb and self.input_pdb.exists():
                # Handle CIF files - convert to PDB for better compatibility
                if self.input_pdb.suffix.lower() in (".cif", ".mmcif"):
                    full_local = self.post_dir / (self.input_pdb.stem + ".pdb")
                    if not _convert_cif_to_pdb(self.input_pdb, full_local):
                        print(f"Warning: Failed to convert {self.input_pdb.name} to PDB", file=sys.stderr)
                        full_local = None
                else:
                    full_local = self.post_dir / self.input_pdb.name
                    try:
                        if full_local.resolve() != self.input_pdb.resolve():
                            shutil.copy2(self.input_pdb, full_local)
                    except Exception:
                        full_local = self.input_pdb
                
                if full_local and full_local.exists():
                    chain_sel = self._ngl_chain_selection()
                    # Base descriptor with initial backbone representation for selected chains
                    structures_desc.append({
                        "file": full_local.name,
                        "name": "Structure",
                        "rep": "backbone",
                        "selection": chain_sel,
                        "colorScheme": "residueindex",
                        "visible": True
                    })

            # Add each solution as a structure with a default licorice base rep
            for i, pdb_file in enumerate(solutions, start=1):
                local_pdb = self.post_dir / pdb_file.name
                shutil.copy2(pdb_file, local_pdb)
                structures_desc.append({
                    "file": local_pdb.name,
                    "name": f"Solution_{i}",
                    "rep": "licorice",
                    "selection": "all",
                    "colorScheme": "residueindex",
                    "visible": True
                })
                # Extra CA spacefill overlay for the solution
                representations.append({
                    "structure": local_pdb.name,
                    "type": "spacefill",
                    "selection": ".CA",
                    "radiusScale": 0.7,
                    "colorScheme": "residueindex"
                })

            # Build final 1.json payload
            ngl_data = {
                "structures": structures_desc,
                "representations": representations,
                "preferences": {"chainsVisibleByDefault": False}
            }

            with open(self.post_dir / "1.json", 'w') as f:
                json.dump(ngl_data, f, indent=2)

            return True, "NGL 1.json written"
            
        except Exception as e:
            return False, f"Error preparing NGL visualization: {e}"

    # ---------------------------
    # Main workflow
    # ---------------------------
    def run(self) -> int:
        """Execute the complete post-analysis workflow.

        Returns
        -------
        int
            Exit code: 0 on success, 1 on failure.
        """
        print("Starting tripeptide loop closure post-analysis...")
        
        # Discover solution files
        ok, msg = self._discover_solution_files()
        print(f"Discovery: {msg}")
        if not ok:
            return 1
        
        # Write summary text
        ok, msg = self._write_summary_text()
        print(f"Summary: {msg}")
        if not ok:
            return 1
        
        # Parse command file to get input PDB and chains (best effort)
        ok_cmd, msg_cmd = self._parse_command_file()
        print(f"Command parse: {msg_cmd}")

        # Prepare viewer assets if requested
        if self.viewer:
            print(f"Preparing {self.viewer.upper()} visualization...")
            
            if self.viewer == "vmd":
                ok, msg = self._prepare_vmd_visualization()
            elif self.viewer == "pymol":
                ok, msg = self._prepare_pymol_visualization()
            elif self.viewer == "ngl":
                ok, msg = self._prepare_ngl_visualization()
            elif self.viewer == "chimerax":
                ok, msg = self._prepare_chimerax_visualization()
            else:
                ok, msg = False, f"Unsupported viewer: {self.viewer}"
            
            print(f"Viewer prep: {msg}")
            if not ok:
                return 1
        
        print("Post-analysis completed successfully!")
        return 0


def parse_args() -> argparse.Namespace:
    """Parse command-line arguments for tripeptide loop closure post-analysis."""
    parser = argparse.ArgumentParser(
        description="Process tripeptide loop closure outputs: count solutions and prepare viewer assets."
    )
    parser.add_argument(
        "-d", "--output-dir", required=True, help="Directory containing run outputs"
    )
    parser.add_argument(
        "-p", "--post-dir", required=True, help="Directory to store post-analysis outputs"
    )
    parser.add_argument(
        "-s", "--solution-index", type=int, default=0,
        help="Solution index to visualize (1-based); 0 means all solutions (default: 0)"
    )
    parser.add_argument(
        "--viewer", choices=["vmd", "pymol", "ngl", "chimerax"], help="Viewer type to prepare assets for"
    )
    return parser.parse_args()


def main() -> int:
    """CLI entrypoint for tripeptide loop closure post-analysis.

    Returns
    -------
    int
        Process exit code: 0 on success, 1 on failure.
    """
    args = parse_args()
    out_dir = Path(args.output_dir).resolve()
    post_dir = Path(args.post_dir).resolve()

    if not out_dir.exists():
        print(f"Error: Output directory does not exist: {out_dir}")
        return 1

    analyzer = TripeptideLoopClosurePostAnalyzer(
        out_dir, 
        post_dir, 
        solution_index=args.solution_index,
        viewer=args.viewer
    )
    
    rc = analyzer.run()
    if rc == 0:
        print(f"Post-analysis outputs written to: {post_dir}")
    else:
        print("Post-analysis failed!")
        
    return rc


if __name__ == "__main__":
    sys.exit(main())