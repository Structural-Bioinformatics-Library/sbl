from __future__ import annotations
import csv
import json
import os
import re
import shutil
import subprocess
import warnings
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Tuple

from vmd_to_chimerax import convert_post_dir  # Core/Molecular_viewers: VMD scene -> ChimeraX script

from SBL.PALSE import *  # type: ignore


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


class InterfaceStringWriter:
    def _reformat(self, content: str, new_width: int = 50) -> str:
        """Reformat interface strings to a compact width, showing only chain header + ruler + sequence."""
        lines = content.strip().split('\n')
        result_lines: List[str] = []
        i = 0
        while i < len(lines):
            line = lines[i]
            stripped = line.strip()

            # Detect chain header: "+++Dumping interface string for chain X"
            if stripped.startswith('+++Dumping interface string for chain'):
                chain_name = stripped.split('chain')[-1].strip()
                result_lines.append(f"\nInterface string for chain {chain_name}:")
                i += 1
                continue

            # Skip verbose diagnostic lines
            if stripped.startswith('--Min-max resids') or \
               stripped.startswith('--Chain') or \
               stripped.startswith('--Interface code') or \
               stripped.startswith('== About to process'):
                i += 1
                continue

            # Ruler line — collect the sequence block that follows it
            if '|' in stripped and ':' in stripped and '.' in stripped and not any(c.isalpha() for c in stripped.replace('|','').replace(':','').replace('.','').replace(' ','')):
                # Skip this ruler; we'll emit our own after collecting the sequence
                i += 1
                sequence_chars: List[str] = []
                start_resid: Optional[int] = None
                while i < len(lines):
                    s = lines[i].strip()
                    if not s or s.startswith('+++'):
                        break
                    parts = s.split()
                    if len(parts) >= 2 and parts[0].lstrip('-').isdigit():
                        if start_resid is None:
                            start_resid = int(parts[0])
                        # Extract sequence segment between first and last number
                        first_num_pos = lines[i].find(parts[0]) + len(parts[0])
                        last_num_pos = lines[i].rfind(parts[-1]) if len(parts) >= 3 and parts[-1].lstrip('-').isdigit() else len(lines[i])
                        if last_num_pos > first_num_pos:
                            seq = lines[i][first_num_pos:last_num_pos].strip()
                            sequence_chars.extend(list(seq))
                    i += 1
                # Emit ruler and re-wrapped chunks
                if sequence_chars and start_resid is not None:
                    ruler_parts = []
                    for j in range(1, new_width + 1):
                        if j % 10 == 0:
                            ruler_parts.append('|')
                        elif j % 5 == 0:
                            ruler_parts.append(':')
                        else:
                            ruler_parts.append('.')
                    result_lines.append('       ' + ''.join(ruler_parts))
                    current = start_resid
                    for chunk_start in range(0, len(sequence_chars), new_width):
                        chunk = sequence_chars[chunk_start:chunk_start + new_width]
                        end_resid = current + len(chunk) - 1
                        result_lines.append(f"{current:>6} {(''.join(chunk)):<{new_width}} {end_resid:>6}")
                        current = end_resid + 1
                continue
            else:
                result_lines.append(line)
                i += 1
        return '\n'.join(result_lines) + '\n'

    def write(self, output_dir: Path, post_dir: Path, wrap_width: Optional[int]) -> Path:
        import shlex
        post_dir.mkdir(parents=True, exist_ok=True)
        out_path = post_dir / 'outputText1.txt'

        # Find a log line with the invoked command
        logs = sorted(output_dir.glob('*__log.txt'))
        if not logs:
            out_path.write_text('No log file found; cannot extract interface strings.\n', encoding='utf-8')
            return out_path
        first_line = ''
        with logs[0].open('r', encoding='utf-8', errors='ignore') as f:
            for line in f:
                if line.strip():
                    first_line = line.strip()
                    break
        if not first_line:
            out_path.write_text('Log file appears empty; cannot extract interface strings.\n', encoding='utf-8')
            return out_path

        tokens = shlex.split(first_line)
        if tokens and tokens[0].lower().startswith('running'):
            tokens = tokens[1:]
        pdb_path: Optional[str] = None
        partners: List[str] = []
        out_dir_raw: Optional[str] = None
        i = 0
        while i < len(tokens):
            t = tokens[i]
            if t in ('-f', '--filename') and i + 1 < len(tokens):
                pdb_path = tokens[i + 1]; i += 2; continue
            if t in ('-P', '--partners') and i + 1 < len(tokens):
                partners.append(tokens[i + 1]); i += 2; continue
            if t in ('-d', '--directory-output') and i + 1 < len(tokens):
                out_dir_raw = tokens[i + 1]; i += 2; continue
            i += 1
        if not pdb_path or len(partners) < 2 or not out_dir_raw:
            out_path.write_text('Missing -f/--filename, -P/--partners or -d in log; cannot compute interface strings.\n', encoding='utf-8')
            return out_path

        tool_exe = 'sbl-misa-generator.py'
        cmd = [tool_exe, '-f', pdb_path, '-P', partners[0], '-P', partners[1], '-d', out_dir_raw, '-o', out_dir_raw, '-v', '2']
        try:
            env = {**os.environ, 'PYTHONUNBUFFERED': '1'}
            proc = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, check=False, env=env)
        except FileNotFoundError:
            out_path.write_text(f'Tool not found: {tool_exe}\n', encoding='utf-8')
            return out_path

        stdout_lines = (proc.stdout or '').splitlines()
        marker = re.compile(r'^XML:.*files were loaded', re.IGNORECASE)
        last_idx = -1
        for idx, ln in enumerate(stdout_lines):
            if marker.match(ln.strip()):
                last_idx = idx
        filtered = stdout_lines[last_idx + 1:] if last_idx >= 0 else stdout_lines
        content = ('\n'.join(filtered)).rstrip() + ('\n' if filtered else '')
        reformat_width = wrap_width if (wrap_width and isinstance(wrap_width, int) and wrap_width > 0) else 50
        content = self._reformat(content, reformat_width)
        out_path.write_text(content, encoding='utf-8')
        return out_path


class SummaryWriter:
    def write(self, output_dir: Path, post_dir: Path) -> Path:
        out = post_dir / 'outputText2.txt'
        logs = sorted(output_dir.glob('sbl-intervor-ABW-atomic*log.txt'))
        if not logs:
            out.write_text('No log file found for statistics extraction.\n', encoding='utf-8')
            return out
        try:
            content = logs[0].read_text(encoding='utf-8', errors='ignore')
        except Exception as e:
            out.write_text(f'Failed to read log: {e}\n', encoding='utf-8')
            return out
        lines: List[str] = []
        # ABW summary
        abw_pattern = r"interface ABW\s*:\s*\n--\s*contacts\s*\(bicolor\s*\+\s*mediated\)\s*:\s*(\d+)\s*=\s*(\d+)\s*\+\s*(\d+)\s*\n--\s*particles:\s*\(A\)\s*(\d+)\s*/\s*(\d+)\s*\(B\)\s*(\d+)\s*/\s*(\d+)\s*\(W\)\s*(\d+)\s*/\s*(\d+)"
        m = re.search(abw_pattern, content, re.MULTILINE)
        if m:
            total, bicolor, mediated = m.groups()[:3]
            a_i, a_t, b_i, b_t, w_i, w_t = m.groups()[3:]
            lines.extend([
                'Statistics:',
                'interface ABW :',
                f'-- contacts (bicolor + mediated): {total} = {bicolor} + {mediated}',
                f'-- particles: (A) {a_i} / {a_t}              (B) {b_i} / {b_t}              (W) {w_i} / {w_t}',
                ''
            ])
        # Bicolor
        bicolor_pattern = r"Bicolor interface AB statistics:\s*\n--\s*number of connected components:\s*(\d+)\s*\n--\s*number of particles per connected component\s*\n((?:--\s*--\s*[\d\s]+\n)*?)--\s*--\s*Total:\s*(\d+)"
        m = re.search(bicolor_pattern, content, re.MULTILINE)
        if m:
            n, comp_text, total = m.groups()
            lines.extend(['Bicolor interface AB statistics:', f'-- number of connected components: {n}', '-- number of particles per connected component'])
            comp_counts: List[str] = []
            for ln in comp_text.strip().split('\n'):
                s = ln.strip()
                if s.startswith('-- --'):
                    comp_counts.extend(s.replace('-- --', '').strip().split())
            if comp_counts:
                lines.append(f"-- -- {' '.join(comp_counts)}")
            lines.extend([f'-- -- Total: {total}', ''])
        # Mediated
        mediated_pattern = r"Mediated interface AW-BW statistics:\s*\n--\s*number of connected components:\s*(\d+)\s*\n--\s*number of particles per connected component\s*\n((?:--\s*--\s*[\d\s]+\n)*?)--\s*--\s*Total:\s*(\d+)"
        m = re.search(mediated_pattern, content, re.MULTILINE)
        if m:
            n, comp_text, total = m.groups()
            lines.extend(['Mediated interface AW-BW statistics:', f'-- number of connected components: {n}', '-- number of particles per connected component'])
            comp_counts = []
            for ln in comp_text.strip().split('\n'):
                s = ln.strip()
                if s.startswith('-- --'):
                    comp_counts.extend(s.replace('-- --', '').strip().split())
            if comp_counts:
                lines.append(f"-- -- {' '.join(comp_counts)}")
            lines.extend([f'-- -- Total: {total}', ''])
        # Tricolor
        tricolor_pattern = r"Tricolor interface ABW statistics:\s*\n--\s*number of connected components:\s*(\d+)\s*\n--\s*number of particles per connected component\s*\n((?:--\s*--\s*[\d\s]+\n)*?)--\s*--\s*Total:\s*(\d+)"
        m = re.search(tricolor_pattern, content, re.MULTILINE)
        if m:
            n, comp_text, total = m.groups()
            lines.extend(['Tricolor interface ABW statistics:', f'-- number of connected components: {n}', '-- number of particles per connected component'])
            comp_counts = []
            for ln in comp_text.strip().split('\n'):
                s = ln.strip()
                if s.startswith('-- --'):
                    comp_counts.extend(s.replace('-- --', '').strip().split())
            if comp_counts:
                lines.append(f"-- -- {' '.join(comp_counts)}")
            lines.extend([f'-- -- Total: {total}', ''])
        if not lines:
            out.write_text('No interface statistics found in log file.\n', encoding='utf-8')
        else:
            out.write_text('\n'.join(lines), encoding='utf-8')
        return out


class TableWriter:
    def write(self, output_dir: Path, post_dir: Path) -> Path:
        out = post_dir / 'outputTable1.csv'
        try:
            db = PALSE_xml_DB()
            db.load_from_directory(str(output_dir), '.*interfaces.xml')
            # AB
            num_atoms_at_AB = db.get_leftmost_data_values_from_database('AB_interface_output/AB_interface_statistics/number_of_particles', int)
            name_first_partner = db.get_leftmost_data_values_from_database('AB_interface_output/AB_interface_statistics/first_partner', str)
            num_atoms_first_partner = db.get_leftmost_data_values_from_database('AB_interface_output/AB_interface_statistics/number_of_particles_of_first_partner', int)
            name_second_partner = db.get_leftmost_data_values_from_database('AB_interface_output/AB_interface_statistics/second_partner', str)
            num_atoms_second_partner = db.get_leftmost_data_values_from_database('AB_interface_output/AB_interface_statistics/number_of_particles_of_second_partner', int)
            connected_component_count = db.get_leftmost_data_values_from_database('AB_interface_output/perimeter_per_connected_component/count', int)
            surface_areas_at_AB_with_A = db.get_leftmost_data_values_from_database('AB_interface_output/total_Voronoi_area_with_A', float)
            # ABW
            num_atoms_at_ABW = db.get_leftmost_data_values_from_database('ABW_interface_output/ABW_interface_statistics/number_of_particles', int)
            name_mediator = db.get_leftmost_data_values_from_database('ABW_interface_output/ABW_interface_statistics/mediator', str)
            num_atoms_first_partner_ABW = db.get_leftmost_data_values_from_database('ABW_interface_output/ABW_interface_statistics/number_of_particles_of_first_partner', int)
            num_atoms_second_partner_ABW = db.get_leftmost_data_values_from_database('ABW_interface_output/ABW_interface_statistics/number_of_particles_of_second_partner', int)
            num_atoms_mediator_ABW = db.get_leftmost_data_values_from_database('ABW_interface_output/ABW_interface_statistics/number_of_particles_of_mediator', int)
            connected_component_count_ABW = db.get_leftmost_data_values_from_database('ABW_interface_output/perimeter_per_connected_component/count', int)
            surface_areas_at_ABW_with_A = db.get_leftmost_data_values_from_database('ABW_interface_output/total_Voronoi_area_with_A', float)
            with out.open('w', newline='') as csvfile:
                w = csv.writer(csvfile)
                w.writerow(['Property', 'Value', 'Unit', 'Tooltip'])
                w.writerow(['Number atoms at the interface AB', num_atoms_at_AB[0], 'atoms', 'Total number of atoms participating in the AB interface interaction'])
                w.writerow([f"Number atoms of partner {name_first_partner[0]} at the interface AB", num_atoms_first_partner[0], 'atoms', f"Number of atoms from partner {name_first_partner[0]} participating in the AB interface interaction"])
                w.writerow([f"Number atoms of partner {name_second_partner[0]} at the interface AB", num_atoms_second_partner[0], 'atoms', f"Number of atoms from partner {name_second_partner[0]} participating in the AB interface interaction"])
                w.writerow(['Number of connected components at the interface AB', connected_component_count[0], 'components', 'Total number of connected components at the AB interface'])
                w.writerow(['Surface area of interface AB', f"{surface_areas_at_AB_with_A[0]:.2f}", 'A^2', 'Voronoi surface area of the AB interface contact region'])
                w.writerow(['Number atoms at the interface ABW', num_atoms_at_ABW[0], 'atoms', 'Total number of atoms participating in the ABW interface interaction (including water molecules)'])
                w.writerow([f"Number atoms of partner {name_first_partner[0]} at the interface ABW", num_atoms_first_partner_ABW[0], 'atoms', f"Number of atoms from partner {name_first_partner[0]} participating in the ABW interface interaction"])
                w.writerow([f"Number atoms of partner {name_second_partner[0]} at the interface ABW", num_atoms_second_partner_ABW[0], 'atoms', f"Number of atoms from partner {name_second_partner[0]} participating in the ABW interface interaction"])
                w.writerow(['Number atoms of mediator at the interface ABW', num_atoms_mediator_ABW[0], 'atoms', 'Number of mediator molecules participating in the ABW interface interaction'])
                w.writerow(['Number of connected components at the interface ABW', connected_component_count_ABW[0], 'components', 'Total number of connected components at the ABW interface'])
                w.writerow(['Surface area of interface ABW', f"{surface_areas_at_ABW_with_A[0]:.2f}", 'A^2', 'Voronoi surface area of the ABW interface contact region (including water-mediated contacts)'])
        except Exception as e:
            with out.open('w', newline='') as csvfile:
                w = csv.writer(csvfile)
                w.writerow(['Property', 'Value', 'Unit', 'Tooltip'])
                w.writerow(['Data Extraction Error', str(e), 'error', 'An error occurred while extracting interface data from XML files'])
        return out


class PDBLocator:
    def find(self, output_dir: Path) -> Optional[str]:
        logs = list(output_dir.glob('*__log.txt'))
        for log in logs:
            try:
                content = log.read_text(encoding='utf-8', errors='ignore')
                import shlex
                for line in content.splitlines():
                    if 'sbl-intervor' in line and ('-f' in line or '--filename' in line):
                        tokens = shlex.split(line)
                        for i, tok in enumerate(tokens):
                            if tok in ('-f', '--filename') and i + 1 < len(tokens):
                                return tokens[i + 1]
            except Exception:
                continue
        return None


class VMDBuilder:
    # Fixed order for VMD sections
    SECTION_ORDER = [
        'AB_Partner_A',
        'AW-BW_Partner_A',
        'AB_Partner_B',
        'AW-BW_Partner_B',
        'AW-BW_Mediator_W',
        'AB_Interface',
        'AW-BW_Interface',
    ]

    def _reorder_vmd_sections(self, lines: List[str]) -> List[str]:
        """Reorder VMD sections based on their names."""
        # Find all "mol new" lines and their indices
        mol_load_indices: List[int] = []
        for i, line in enumerate(lines):
            if 'mol new' in line:
                mol_load_indices.append(i)
        
        if len(mol_load_indices) < 2:
            return lines  # Nothing to reorder
        
        # Extract sections: each section starts at (mol_load_index - 1) and ends before (next_mol_load_index - 1)
        sections: Dict[str, List[str]] = {}
        for idx, mol_idx in enumerate(mol_load_indices):
            start = max(0, mol_idx - 1)
            if idx + 1 < len(mol_load_indices):
                end = mol_load_indices[idx + 1] - 1
            else:
                end = len(lines)
            
            section_lines = lines[start:end]
            
            # Find the section name from "mol rename top {NAME}"
            section_name = ""
            for line in section_lines:
                if 'mol rename top' in line:
                    match = re.search(r'mol rename top \{([^}]+)\}', line)
                    if match:
                        section_name = match.group(1)
                        break
            
            if section_name:
                sections[section_name] = section_lines
        
        # Reconstruct lines in the fixed order
        reordered_lines: List[str] = []
        for name in self.SECTION_ORDER:
            if name in sections:
                reordered_lines.extend(sections[name])
        
        return reordered_lines

    def create(self, output_dir: Path, post_dir: Path, pdb_file: str) -> Path:
        vmd_files = list(output_dir.glob('sbl-intervor*.vmd'))
        out = post_dir / '1.vmd'
        if not vmd_files:
            out.write_text('No VMD intervor file found\n', encoding='utf-8')
            return out
        src = vmd_files[0]
        lines = src.read_text().splitlines(True)
        
        # Reorder sections based on their names
        lines = self._reorder_vmd_sections(lines)

        # A blank PDB chain is emitted as ``chain   and``, which is not a
        # valid VMD selection. VMD exposes unspecified PDB chains as ``X``.
        in_mediator_water_section = False
        for i, line in enumerate(lines):
            if 'mol new' in line:
                in_mediator_water_section = False
            match = re.search(r'mol rename top \{([^}]+)\}', line)
            if match:
                in_mediator_water_section = match.group(1) == 'AW-BW_Mediator_W'
            if in_mediator_water_section:
                lines[i] = re.sub(
                    r'\(chain[ \t]+and(?=[ \t]+resid\b)',
                    '(chain X and',
                    line,
                )
        
        # Handle CIF files - VMD doesn't support CIF well, convert to PDB
        pdb_path = Path(pdb_file)
        ext = pdb_path.suffix.lower()
        structure_file = pdb_file
        
        if ext in ('.cif', '.mmcif'):
            # Convert CIF to PDB for VMD compatibility
            converted = _convert_cif_to_pdb(pdb_path, post_dir)
            if converted:
                structure_file = str(converted)
        
        new_lines: List[str] = [
            '# Load protein structure\n',
            f'mol new {structure_file}\n',
            'set mol1 [molinfo top]\n',
            'set molid(1) $mol1\n',
            '\n',
            '# Set graphics color\n',
            'graphics top color 7\n',
            '\n',
            '# Display protein structure\n',
            'mol modselect 0 top protein\n',
            'mol modstyle 0 top NewCartoon 0.300000 10.000000 4.100000 0\n',
            'mol modcolor 0 top Chain\n',
            '\n',
            '# Load interface visualization\n',
        ]
        new_lines.extend(lines)
        new_lines.extend([
            '\n# Set display preferences\n',
            'color Display Background white\n',
            'display projection orthographic\n',
            'display depthcue off\n',
            'axes location off\n',
        ])
        out.write_text(''.join(new_lines), encoding='utf-8')
        return out


class PyMOLBuilder:
    def create(self, output_dir: Path, post_dir: Path, pdb_file: str) -> Path:
        py_files = [p for p in output_dir.glob('sbl-intervor*.py') if not p.name.endswith('_chimerax.py')]
        out = post_dir / '1.py'
        if not py_files:
            out.write_text("from pymol import cmd\nfrom pymol import util\ncmd.reinitialize()\n" +
                           f"cmd.load('{pdb_file}')\ncmd.show('cartoon')\nutil.cbc()\ncmd.bg_color('white')\n",
                           encoding='utf-8')
            return out
        src = py_files[0]
        src_lines = src.read_text(encoding='utf-8', errors='ignore').splitlines(True)
        new_lines: List[str] = []
        inserted_loader = False
        for line in src_lines:
            new_lines.append(line)
            if (not inserted_loader) and ('from pymol import cmd' in line):
                inserted_loader = True
                new_lines.append('from pymol import util\n')
                new_lines.append(f"cmd.load('{pdb_file}')\n")
                new_lines.append('try:\n')
                new_lines.append("    cmd.show('cartoon')\n")
                new_lines.append("    util.cbc()\n")
                new_lines.append('except Exception:\n')
                new_lines.append('    pass\n')
                new_lines.append("cmd.bg_color('white')\n")
        # Replace partner CGO load blocks with selection-based extraction
        if_cgo_re = re.compile(r'^\s*if\s+cgolist\s*:\s*$')
        load_cgo_re = re.compile(r"^\s*cmd\.load_cgo\(\s*cgolist\s*,\s*['\"](?P<name>[^'\"]+)['\"]\s*,\s*\d+\s*\)\s*$")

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
                    name = m.group('name')
                    if is_partner_like(name):
                        j = i + 2
                        if j < n and new_lines[j].strip().startswith('cgolist') and '=' in new_lines[j]:
                            j += 1
                        processed.append(f"# Build molecular object from accumulated selection for '{name}' (fallback to CGO if empty)\n")
                        processed.append("obj_name = '%s'\n" % name)
                        processed.append('try:\n')
                        processed.append("    _have_sel = ('selection' in globals() or 'selection' in locals()) and bool(selection)\n")
                        processed.append('    _made = False\n')
                        processed.append('    if _have_sel:\n')
                        processed.append("        cmd.select('tmp_sel', selection)\n")
                        processed.append("        if cmd.count_atoms('tmp_sel') > 0:\n")
                        processed.append("            cmd.create(obj_name, 'tmp_sel')\n")
                        processed.append("            _made = (cmd.count_atoms(obj_name) > 0)\n")
                        processed.append("        cmd.delete('tmp_sel')\n")
                        processed.append('    if not _made:\n')
                        processed.append("        try: cmd.load_cgo(cgolist, '%s', 1)\n" % name)
                        processed.append('        except Exception: pass\n')
                        processed.append('    if _have_sel:\n')
                        processed.append('        del selection  # reset only if it was used\n')
                        processed.append('except Exception as _e:\n')
                        processed.append("    print(f'PyMOL partner build warning (%s): {_e}')\n" % name)
                        processed.append('cgolist = []\n')
                        i = j
                        continue
            processed.append(line)
            i += 1
        processed = [re.sub(r"([\"'])AW_BW_", r"\1AW-BW_", line) for line in processed]
        out.write_text(''.join(processed), encoding='utf-8')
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
    def _to_ranges(self, resids: List[int]) -> List[str]:
        out: List[str] = []
        if not resids:
            return out
        resids = sorted(resids)
        start = prev = resids[0]
        for r in resids[1:]:
            if r == prev + 1:
                prev = r; continue
            out.append(f"{start}-{prev}" if start != prev else f"{start}")
            start = prev = r
        out.append(f"{start}-{prev}" if start != prev else f"{start}")
        return out

    def _to_ngl_residue_list(self, resids: List[int]) -> str:
        if not resids:
            return ''
        resids = sorted(resids)
        parts: List[str] = []
        start = prev = resids[0]
        for r in resids[1:]:
            if r == prev + 1:
                prev = r; continue
            parts.append(str(start) if start == prev else f"{start}-{prev}")
            start = prev = r
        parts.append(str(start) if start == prev else f"{start}-{prev}")
        return ' or '.join(parts)

    def _parse_vmd_to_ngl_json(self, vmd_path: Path, json_out: Path, pdb_file: str) -> None:
        def norm_obj(name: str) -> str:
            return name.replace('AW_BW', 'AW-BW')
        cylinders: List[Dict[str, object]] = []
        triangles: List[Dict[str, object]] = []
        selections_map: Dict[str, Dict[str, set]] = {}
        ren_top_re = re.compile(r"^\s*mol\s+rename\s+top\s+\{([^}]+)\}")
        tri_re = re.compile(r"graphics\s+top\s+triangle\s+\{([^}]+)\}\s+\{([^}]+)\}\s+\{([^}]+)\}")
        cyl_re = re.compile(r"graphics\s+top\scylinder\s+\{([^}]+)\}\s+\{([^}]+)\}\s+radius\s+([0-9.]+)")
        frag_re = re.compile(r"\(chain\s+([A-Za-z0-9])\s+and\s+resid\s+(\d+)\s+and\s+name\s+[A-Za-z0-9]+\)")
        current_obj: Optional[str] = None
        try:
            for raw in vmd_path.read_text(encoding='utf-8', errors='ignore').splitlines():
                line = raw.strip()
                m = ren_top_re.match(line)
                if m:
                    current_obj = norm_obj(m.group(1)); continue
                m_tri = tri_re.search(line)
                if m_tri:
                    try:
                        ax, ay, az = [float(x) for x in m_tri.group(1).split()]
                        bx, by, bz = [float(x) for x in m_tri.group(2).split()]
                        cx, cy, cz = [float(x) for x in m_tri.group(3).split()]
                        triangles.append({'a':[ax,ay,az], 'b':[bx,by,bz], 'c':[cx,cy,cz]})
                    except Exception:
                        pass
                    continue
                m_cyl = cyl_re.search(line)
                if m_cyl:
                    try:
                        sx, sy, sz = [float(x) for x in m_cyl.group(1).split()]
                        ex, ey, ez = [float(x) for x in m_cyl.group(2).split()]
                        radius = float(m_cyl.group(3))
                        cylinders.append({'start':[sx,sy,sz], 'end':[ex,ey,ez], 'radius':radius})
                    except Exception:
                        pass
                    continue
                if current_obj and (('Partner_' in current_obj) or ('Mediator_' in current_obj)):
                    for sm in frag_re.finditer(line):
                        chain = sm.group(1)
                        resid = int(sm.group(2))
                        selections_map.setdefault(current_obj, {}).setdefault(chain, set()).add(resid)
        except Exception as e:
            print(f'Error parsing VMD for NGL: {e}')
        selections_expr: Dict[str, str] = {}
        for obj, chains in selections_map.items():
            parts: List[str] = []
            for chain_id in sorted(chains.keys()):
                residue_list = self._to_ngl_residue_list(list(chains[chain_id]))
                if residue_list:
                    parts.append(f':{chain_id} and ({residue_list})')
            if parts:
                selections_expr[obj] = ' or '.join(parts)
        pdb_basename = os.path.basename(pdb_file)
        payload = {
            'cylinders': cylinders,
            'triangles': triangles,
            'selections': selections_expr,
            'structures': [
                {
                    'file': pdb_basename,
                    'rep': 'cartoon',
                    'selection': 'protein',
                    'opacity': 0.8,
                    'colorScheme': 'chainid',
                }
            ],
        }
        json_out.write_text(json.dumps(payload, indent=2), encoding='utf-8')

    def create(self, output_dir: Path, post_dir: Path, pdb_file: str) -> Path:
        post_dir.mkdir(parents=True, exist_ok=True)
        pdb_src = Path(pdb_file)
        pdb_basename = os.path.basename(str(pdb_src))
        target_pdb = post_dir / pdb_basename
        try:
            if pdb_src.resolve() != target_pdb.resolve():
                if not target_pdb.exists():
                    shutil.copyfile(pdb_src, target_pdb)
        except Exception as e:
            print(f'Warning: failed to copy PDB to {target_pdb}: {e}')
        vmd_candidates = sorted(output_dir.glob('sbl-intervor*interfaces.vmd')) or \
                         sorted(output_dir.glob('sbl-intervor*.vmd'))
        out = post_dir / '1.json'
        if not vmd_candidates:
            payload = {
                'cylinders': [],
                'triangles': [],
                'selections': {},
                'structures': [
                    {
                        'file': pdb_basename,
                        'rep': 'cartoon',
                        'selection': 'protein',
                        'opacity': 0.8,
                        'colorScheme': 'chainid',
                    }
                ],
            }
            out.write_text(json.dumps(payload, indent=2), encoding='utf-8')
            return out
        self._parse_vmd_to_ngl_json(vmd_candidates[0], out, str(target_pdb if target_pdb.exists() else pdb_src))
        return out
