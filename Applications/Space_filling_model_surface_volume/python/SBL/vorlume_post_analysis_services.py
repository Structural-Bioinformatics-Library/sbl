from __future__ import annotations
import csv, json, os, re, warnings, shutil
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Tuple

from vmd_to_chimerax import convert_post_dir  # Core/Molecular_viewers: VMD scene -> ChimeraX script

import matplotlib.pyplot as plt
import numpy as np

from SBL.PALSE import *
SBL_AVAILABLE = True

@dataclass
class AnalysisData:
    areas: List[float]
    volumes: List[float]
    props: Dict[str, float]  # parsed from logs
    
    
class XMLExtractor:
    def extract(self, output_dir: Path) -> Tuple[List[float], List[float]]:
        db = PALSE_xml_DB()
        db.load_from_directory(str(output_dir), ".*volumes.xml")
        areas = db.get_all_data_values_from_database("restrictions/item/total_area", float)
        areas = PALSE_DS_manipulator.convert_listoflists_to_list(areas)
        volumes = db.get_all_data_values_from_database("restrictions/item/total_volume", float)
        volumes = PALSE_DS_manipulator.convert_listoflists_to_list(volumes)
        return areas, volumes
        
        
class LogParser:
    def parse(self, output_dir: Path) -> Dict[str, float]:
        props: Dict[str, float] = {}
        for log_file in sorted(output_dir.glob("*log*.txt")):
            try:
                for line in log_file.read_text(encoding="utf-8", errors="ignore").splitlines():
                    s = line.strip()
                    if s.startswith("-- Betti numbers"):
                        parts = s.split()
                        if len(parts) >= 3:
                            props["connected_components"] = self._i(parts[-3]) or 0
                            props["tunnels"] = self._i(parts[-2]) or 0
                            props["cavities"] = self._i(parts[-1]) or 0
                    elif "-- Exterior" in s:
                        props["external_surface"] = self._f(s.split()[-1]) or 0.0
                    elif "-- Cavities" in s and "surface" not in s.lower():
                        props["cavity_surface"] = self._f(s.split()[-1]) or 0.0
                    elif "-- Total" in s and "surface" in s.lower():
                        props["total_surface"] = self._f(s.split()[-1]) or 0.0
                    elif "-- Inside" in s:
                        props["atomic_volume"] = self._f(s.split()[-1]) or 0.0
                break
            except Exception:
                continue
        return props

    def _f(self, x: str) -> Optional[float]:
        try: return float(x)
        except Exception: return None

    def _i(self, x: str) -> Optional[int]:
        try: return int(x)
        except Exception: return None
        
        
class TextWriter:
    def write(self, path: Path, data: AnalysisData) -> None:
        lines: List[str] = ["Report", "-------------------------"]
        if data.areas: lines.append(f"Average surface area of atomic restrictions: {np.mean(data.areas):.2f}")
        if data.volumes: lines.append(f"Average volume of atomic restrictions: {np.mean(data.volumes):.2f}")
        for key in ("connected_components","tunnels","cavities"):
            if key in data.props: lines.append(f"{key.replace('_',' ').title()}: {int(data.props[key])}")
        if "external_surface" in data.props: lines.append(f"External surface [A^2]: {data.props['external_surface']:.2f}")
        if "cavity_surface" in data.props: lines.append(f"Total cavity surface [A^2]: {data.props['cavity_surface']:.2f}")
        if "total_surface" in data.props: lines.append(f"Total surface (external+cavities) [A^2]: {data.props['total_surface']:.2f}")
        if "atomic_volume" in data.props: lines.append(f"Total atomic volume [A^3]: {data.props['atomic_volume']:.2f}")
        path.write_text("\n".join(lines) + "\n", encoding="utf-8")
        
        
class TableWriter:
    def write(self, path: Path, data: AnalysisData) -> None:
        with path.open("w", newline="") as csvfile:
            w = csv.writer(csvfile)
            w.writerow(["Property", "Value", "Unit", "Tooltip"])
            if data.areas:
                w.writerow(["Surface Area Count", len(data.areas), "points", "Number of atomic restriction surface area measurements"])
                w.writerow(["Average Surface Area", f"{np.mean(data.areas):.2f}", "A^2", "Mean surface area across all atomic restrictions"])
                w.writerow(["Surface Area Std Dev", f"{np.std(data.areas):.2f}", "A^2", "Standard deviation of surface area measurements"])
                w.writerow(["Min Surface Area", f"{np.min(data.areas):.2f}", "A^2", "Smallest surface area found in the dataset"])
                w.writerow(["Max Surface Area", f"{np.max(data.areas):.2f}", "A^2", "Largest surface area found in the dataset"])
            if data.volumes:
                w.writerow(["Volume Count", len(data.volumes), "points", "Number of atomic restriction volume measurements"])
                w.writerow(["Average Volume", f"{np.mean(data.volumes):.2f}", "A^3", "Mean volume across all atomic restrictions"])
                w.writerow(["Volume Std Dev", f"{np.std(data.volumes):.2f}", "A^3", "Standard deviation of volume measurements"])
                w.writerow(["Min Volume", f"{np.min(data.volumes):.2f}", "A^3", "Smallest volume found in the dataset"])
                w.writerow(["Max Volume", f"{np.max(data.volumes):.2f}", "A^3", "Largest volume found in the dataset"])
            for key, unit, tip in [
                ("connected_components", "count", "Number of separate connected molecular components (Betti number β₀)"),
                ("tunnels", "count", "Number of topological tunnels or holes in the structure (Betti number β₁)"),
                ("cavities", "count", "Number of enclosed cavities or voids in the structure (Betti number β₂)"),
                ("external_surface", "A^2", "Surface area of the molecule's exterior boundary"),
                ("cavity_surface", "A^2", "Total surface area of all internal cavities"),
                ("total_surface", "A^2", "Combined external and cavity surface areas"),
                ("atomic_volume", "A^3", "Total volume occupied by all atoms in the structure"),
            ]:
                if key in data.props:
                    val = int(data.props[key]) if unit == "count" else f"{data.props[key]:.2f}"
                    w.writerow([key.replace("_"," ").title(), val, unit, tip])

                    
class Plotter:
    def plot_hist(self, values: List[float], img_path: Path, title: str, color: str) -> None:
        if not values: return
        dat_path = img_path.with_suffix(".dat")
        dat_path.write_text(f"# {title}, Count\n" + "\n".join(map(str, values)) + "\n", encoding="utf-8")
        plt.figure(figsize=(6, 4))
        plt.hist(values, bins=30, density=True, color=color, alpha=0.7, edgecolor="black")
        plt.xlabel(title)
        plt.ylabel("Count")
        plt.grid(True, alpha=0.3)
        plt.tight_layout()
        plt.savefig(img_path, dpi=300, bbox_inches="tight")
        plt.close()
        
        
class PDBLocator:
    def find(self, output_dir: Path) -> Optional[str]:
        for log in sorted(output_dir.glob("sbl-*log*.txt")):
            try:
                for line in log.read_text(encoding="utf-8", errors="ignore").splitlines():
                    if "Running:" in line and "--filename" in line:
                        m = re.search(r'--filename\s+([^\s]+)', line)
                        if m and os.path.exists(m.group(1)):
                            return m.group(1)
            except Exception:
                continue
        return None
    
    
class VMDBuilder:
    def create(self, output_dir: Path, post_dir: Path, pdb_file: str) -> Path:
        vmds = sorted(output_dir.glob("sbl-*boundary.vmd"))
        out = post_dir / "1.vmd"
        if not vmds:
            out.write_text(f"mol new {pdb_file}\ncolor Display Background white\n", encoding="utf-8")
            return out
        src = vmds[0]
        lines_out: List[str] = [
            "# Load protein structure\n",
            f"mol new {pdb_file}\n",
            "mol delrep 0 top\n",
            "mol representation NewCartoon\n",
            "mol addrep top\n",
            "\n# Load boundary visualization\n",
        ]
        for line in src.read_text(encoding="utf-8", errors="ignore").splitlines(True):
            s = line.strip()
            if s.startswith('lassign [molinfo top get filename] fname'): continue
            if s.startswith('mol new $fname'):
                lines_out.append(f"mol new {pdb_file}\n")
            else:
                lines_out.append(line)
        lines_out.append("\ncolor Display Background white\n")
        out.write_text("".join(lines_out), encoding="utf-8")
        return out
    
    
class PyMOLBuilder:
    def create(self, output_dir: Path, post_dir: Path, pdb_file: str) -> Path:
        pys = sorted(output_dir.glob("sbl-*boundary.py"))
        out = post_dir / "1.py"
        if not pys:
            out.write_text("from pymol import cmd\ncmd.reinitialize()\n"
                           f"cmd.load('{pdb_file}')\ncmd.show('cartoon')\ncmd.bg_color('white')\n",
                           encoding="utf-8")
            return out
        src = pys[0]
        new_lines: List[str] = []
        for i, line in enumerate(src.read_text(encoding="utf-8", errors="ignore").splitlines(True)):
            new_lines.append(line)
            if i == 5:
                new_lines.append(f"cmd.load('{pdb_file}')\n")
                new_lines.append("cmd.show('cartoon')\n")
        new_lines.append("cmd.bg_color('white')\n")
        out.write_text("".join(new_lines), encoding="utf-8")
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
    # VMD color index to RGB mapping (standard VMD colors)
    VMD_COLORS: Dict[int, List[float]] = {
        0: [0.0, 0.0, 1.0],      # blue
        1: [1.0, 0.0, 0.0],      # red
        2: [0.35, 0.35, 0.35],   # gray
        3: [1.0, 0.5, 0.0],      # orange
        4: [1.0, 1.0, 0.0],      # yellow
        5: [0.5, 0.5, 0.2],      # tan
        6: [0.6, 0.6, 0.6],      # silver
        7: [0.0, 1.0, 0.0],      # green
        8: [1.0, 1.0, 1.0],      # white
        9: [1.0, 0.6, 0.6],      # pink
        10: [0.25, 0.75, 0.75],  # cyan
        11: [0.65, 0.0, 0.65],   # purple
        12: [0.5, 0.9, 0.4],     # lime
        13: [0.9, 0.4, 0.7],     # mauve
        14: [0.5, 0.3, 0.0],     # ochre
        15: [0.5, 0.5, 0.75],    # iceblue
        16: [0.0, 0.0, 0.0],     # black
        17: [0.88, 0.97, 0.02],  # yellow2
        18: [0.55, 0.9, 0.02],   # yellow3
        19: [0.0, 0.9, 0.04],    # green2
        20: [0.0, 0.9, 0.5],     # green3
        21: [0.0, 0.88, 1.0],    # cyan2
        22: [0.0, 0.76, 1.0],    # cyan3
        23: [0.02, 0.38, 0.67],  # blue2
        24: [0.01, 0.04, 0.93],  # blue3
        25: [0.27, 0.0, 0.98],   # violet
        26: [0.45, 0.0, 0.9],    # violet2
        27: [0.9, 0.0, 0.9],     # magenta
        28: [1.0, 0.0, 0.66],    # magenta2
        29: [0.98, 0.0, 0.23],   # red2
        30: [0.81, 0.0, 0.0],    # red3
        31: [0.89, 0.35, 0.0],   # orange2
        32: [0.96, 0.72, 0.0],   # orange3
    }

    def create(self, output_dir: Path, post_dir: Path, pdb_file: str) -> Path:
        vmds = sorted(output_dir.glob("sbl-*boundary.vmd"))
        out = post_dir / "1.json"
        cylinders: List[Dict[str, object]] = []
        current_color: List[float] = [1.0, 0.0, 0.0]  # default to red
        if vmds:
            for line in vmds[0].read_text(encoding="utf-8", errors="ignore").splitlines():
                # Parse color changes
                if line.startswith("graphics top color"):
                    parts = line.split()
                    if len(parts) >= 4:
                        try:
                            color_idx = int(parts[3])
                            current_color = self.VMD_COLORS.get(color_idx, [1.0, 0.0, 0.0])
                        except ValueError:
                            pass
                elif line.startswith("graphics top cylinder"):
                    f = line.split()
                    if len(f) >= 11:
                        start = [float(f[3].strip("{}")), float(f[4]), float(f[5].strip("{}"))]
                        end   = [float(f[6].strip("{}")), float(f[7]), float(f[8].strip("{}"))]
                        radius = float(f[10])
                        cylinders.append({"start": start, "end": end, "radius": radius, "color": list(current_color)})
        # Ensure the PDB is available relative to the post directory and reference it by basename
        pdb_basename = os.path.basename(pdb_file)
        try:
            target_pdb = post_dir / pdb_basename
            if os.path.abspath(pdb_file) != str(target_pdb):
                if not target_pdb.exists():
                    shutil.copy2(pdb_file, target_pdb)
        except Exception:
            # Non-fatal: if copy fails, keep using the basename; GUI pipeline will attempt resolution
            pass

        payload = {
            "cylinders": cylinders,
            "structures": [
                {
                    "file": pdb_basename,
                    "rep": "cartoon",
                    "selection": "protein",
                    "opacity": 0.8,
                }
            ],
        }
        out.write_text(json.dumps(payload, indent=2), encoding="utf-8")
        return out