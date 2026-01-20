from __future__ import annotations
from dataclasses import dataclass
from pathlib import Path
from typing import Optional, List, Dict
import csv
import shutil
import glob
import json
import os


@dataclass
class AFStats:
	name: str
	num_aa: int
	q25: float
	ar25: int
	cdf25: float
	q75: float
	ar75: int
	cdf75: float
	FPCP: float
	meanP: float
	persH: float
	t0dot025: float
	PLM0dot025: int
	t0dot05: float
	PLM0dot05: int
	t0dot15: float
	PLM0dot15: int
	NCC_max_arity: int
	NCC_max_pLDDT: int


class StatsParser:
	"""Parse *afstats.csv into AFStats dataclass.

	Expects a header like:
	name,num_aa,q25,ar25,cdf25,q75,ar75,cdf75,FPCP,meanP,persH,t0dot025,PLM0dot025,t0dot05,PLM0dot05,t0dot15,PLM0dot15,NCC_max_arity,NCC_max_pLDDT
	"""

	def parse(self, output_dir: Path) -> Optional[AFStats]:
		files = sorted(output_dir.glob("*afstats.csv"))
		if not files:
			return None
		f = files[0]
		try:
			rows: List[List[str]] = []
			with f.open("r", encoding="utf-8") as fh:
				for row in csv.reader(fh):
					if not row:
						continue
					# ignore comment line beginning with '#'
					if row[0].startswith('#'):
						continue
					rows.append(row)
			if len(rows) < 2:
				return None
			header = rows[0]
			data = rows[1]
			# Map by index as specified in the request
			return AFStats(
				name=data[0],
				num_aa=int(float(data[1])),
				q25=float(data[2]),
				ar25=int(float(data[3])),
				cdf25=float(data[4]),
				q75=float(data[5]),
				ar75=int(float(data[6])),
				cdf75=float(data[7]),
				FPCP=float(data[8]),
				meanP=float(data[9]),
				persH=float(data[10]),
				t0dot025=float(data[11]),
				PLM0dot025=int(float(data[12])),
				t0dot05=float(data[13]),
				PLM0dot05=int(float(data[14])),
				t0dot15=float(data[15]),
				PLM0dot15=int(float(data[16])),
				NCC_max_arity=int(float(data[17])),
				NCC_max_pLDDT=int(float(data[18])),
			)
		except Exception:
			return None


class TextWriter:
	def write(self, path: Path, stats: Optional[AFStats]) -> None:
		lines: List[str] = []
		lines.append("AlphaFold DB run report")
		lines.append("-------------------------")
		if stats:
			lines.append(f"Name: {stats.name}")
			lines.append(f"Residues: {stats.num_aa}")
			lines.append(f"meanP: {stats.meanP:.3f}")
			lines.append(f"FPCP: {stats.FPCP:.4f}")
			lines.append(f"persH: {stats.persH:.4f}")
		else:
			lines.append("No afstats parsed.")
		path.write_text("\n".join(lines) + "\n", encoding="utf-8")


class TableWriter:
	"""Write outputTable1.csv with the same style as Vorlume post analysis (headers + tooltip)."""

	def write(self, path: Path, stats: Optional[AFStats]) -> None:
		with path.open("w", newline="") as csvfile:
			w = csv.writer(csvfile)
			# Match Vorlume format: Property, Value, Unit, Tooltip
			w.writerow(["Property", "Value", "Unit", "Tooltip"])
			if not stats:
				w.writerow(["Info", "No statistics available", "", "afstats.csv not found or unreadable"]) 
				return

			rows = [
				("Sequence Length", stats.num_aa, "aa", "Number of amino acids"),
				("pLDDT Mean (meanP)", f"{stats.meanP:.3f}", "", "Average pLDDT confidence score"),
				("FPCP", f"{stats.FPCP:.4f}", "", "Fraction of positions crossing threshold (custom)"),
				("Persistence H (persH)", f"{stats.persH:.4f}", "", "Persistence-based measure"),
				("q25", f"{stats.q25:.2f}", "", "First quartile of pLDDT"),
				("q75", f"{stats.q75:.2f}", "", "Third quartile of pLDDT"),
				("ar25", stats.ar25, "", "Arity at q25"),
				("ar75", stats.ar75, "", "Arity at q75"),
				("cdf25", f"{stats.cdf25:.2f}", "", "CDF at q25"),
				("cdf75", f"{stats.cdf75:.2f}", "", "CDF at q75"),
				("t=0.025", f"{stats.t0dot025:.3f}", "", "Threshold 0.025"),
				("PLM 0.025", stats.PLM0dot025, "", "Piecewise linear model at 0.025"),
				("t=0.05", f"{stats.t0dot05:.3f}", "", "Threshold 0.05"),
				("PLM 0.05", stats.PLM0dot05, "", "Piecewise linear model at 0.05"),
				("t=0.15", f"{stats.t0dot15:.3f}", "", "Threshold 0.15"),
				("PLM 0.15", stats.PLM0dot15, "", "Piecewise linear model at 0.15"),
				("NCC max arity", stats.NCC_max_arity, "", "Maximum arity of non-covalent contacts"),
				("NCC max pLDDT", stats.NCC_max_pLDDT, "", "pLDDT at maximum arity"),
			]
			for prop, val, unit, tip in rows:
				w.writerow([prop, val, unit, tip])


class AssetCopier:
	def copy_first_match(self, output_dir: Path, pattern: str, dest: Path) -> None:
		try:
			matches = glob.glob(str(output_dir / pattern))
			if not matches:
				return
			src = Path(sorted(matches)[0])
			dest.parent.mkdir(parents=True, exist_ok=True)
			shutil.copy2(src, dest)
		except Exception:
			# best-effort copy
			pass


class PDBLocator:
	"""Locate the input PDB file from output directory by parsing sbl_command.txt."""

	def find(self, output_dir: Path) -> Optional[str]:
		"""Find PDB file by parsing the command from sbl_command.txt."""
		cmd_file = output_dir / "sbl_command.txt"
		if not cmd_file.exists():
			return None
		try:
			content = cmd_file.read_text(encoding="utf-8").strip()
			# Parse --ifpaths argument
			import shlex
			tokens = shlex.split(content)
			for i, token in enumerate(tokens):
				if token == "--ifpaths" and i + 1 < len(tokens):
					pdb_path = tokens[i + 1]
					if os.path.exists(pdb_path):
						return pdb_path
		except Exception:
			pass
		return None


class VMDBuilder:
	"""Generate VMD script for pLDDT-colored structure visualization.

	AlphaFold pLDDT color scheme:
	- Blue: pLDDT >= 90 (very high confidence)
	- Cyan: 70 <= pLDDT < 90 (confident)
	- Yellow: 50 <= pLDDT < 70 (low confidence)
	- Orange: pLDDT < 50 (very low confidence)
	"""

	def create(self, post_dir: Path, pdb_file: str) -> Path:
		post_dir.mkdir(parents=True, exist_ok=True)
		out = post_dir / "1.vmd"

		pdb_basename = os.path.basename(pdb_file)
		# Copy PDB to post_dir for portability
		target_pdb = post_dir / pdb_basename
		try:
			if Path(pdb_file).resolve() != target_pdb.resolve():
				shutil.copy2(pdb_file, target_pdb)
		except Exception as e:
			print(f"Warning: failed to copy PDB to {target_pdb}: {e}")

		lines = [
			"# VMD script for AlphaFold structure colored by pLDDT\n",
			"# AlphaFold pLDDT confidence coloring scheme:\n",
			"#   Blue (1 0 0 0): pLDDT >= 90 (very high confidence)\n",
			"#   Cyan (0 1 1 0): 70 <= pLDDT < 90 (confident)\n",
			"#   Yellow (1 1 0 0): 50 <= pLDDT < 70 (low confidence)\n",
			"#   Orange (1 0.5 0 0): pLDDT < 50 (very low confidence)\n",
			"\n",
			"# Load the structure\n",
			f"mol load pdb {target_pdb}\n",
			"set mol [molinfo top]\n",
			"\n",
			"# Set display settings\n",
			"display projection orthographic\n",
			"display depthcue off\n",
			"axes location off\n",
			"color Display Background white\n",
			"\n",
			"# Show protein as cartoon\n",
			"mol delrep 0 $mol\n",
			"mol representation NewCartoon 0.300000 10.000000 4.100000 0\n",
			"mol selection {protein}\n",
			"mol addrep $mol\n",
			"\n",
			"# Define custom colors for pLDDT ranges\n",
			"# Color IDs: 0=blue, 10=cyan, 4=yellow, 3=orange\n",
			"\n",
			"# Color by pLDDT (stored in B-factor/beta column)\n",
			"# Very high confidence (pLDDT >= 90): Blue\n",
			"mol representation NewCartoon 0.300000 10.000000 4.100000 0\n",
			"mol selection {protein and beta >= 90}\n",
			"mol color ColorID 0\n",
			"mol addrep $mol\n",
			"\n",
			"# Confident (70 <= pLDDT < 90): Cyan\n",
			"mol representation NewCartoon 0.300000 10.000000 4.100000 0\n",
			"mol selection {protein and beta >= 70 and beta < 90}\n",
			"mol color ColorID 10\n",
			"mol addrep $mol\n",
			"\n",
			"# Low confidence (50 <= pLDDT < 70): Yellow\n",
			"mol representation NewCartoon 0.300000 10.000000 4.100000 0\n",
			"mol selection {protein and beta >= 50 and beta < 70}\n",
			"mol color ColorID 4\n",
			"mol addrep $mol\n",
			"\n",
			"# Very low confidence (pLDDT < 50): Orange\n",
			"mol representation NewCartoon 0.300000 10.000000 4.100000 0\n",
			"mol selection {protein and beta < 50}\n",
			"mol color ColorID 3\n",
			"mol addrep $mol\n",
			"\n",
			"# Delete the initial default representation\n",
			"mol delrep 0 $mol\n",
		]

		out.write_text("".join(lines), encoding="utf-8")
		return out


class PyMOLBuilder:
	"""Generate PyMOL script for pLDDT-colored structure visualization.

	AlphaFold pLDDT color scheme:
	- Blue: pLDDT >= 90 (very high confidence)
	- Cyan: 70 <= pLDDT < 90 (confident)
	- Yellow: 50 <= pLDDT < 70 (low confidence)
	- Orange: pLDDT < 50 (very low confidence)
	"""

	def create(self, post_dir: Path, pdb_file: str) -> Path:
		post_dir.mkdir(parents=True, exist_ok=True)
		out = post_dir / "1.py"

		pdb_basename = os.path.basename(pdb_file)
		# Copy PDB to post_dir for portability
		target_pdb = post_dir / pdb_basename
		try:
			if Path(pdb_file).resolve() != target_pdb.resolve():
				shutil.copy2(pdb_file, target_pdb)
		except Exception as e:
			print(f"Warning: failed to copy PDB to {target_pdb}: {e}")

		lines = [
			"# PyMOL script for AlphaFold structure colored by pLDDT\n",
			"# AlphaFold pLDDT confidence coloring scheme:\n",
			"#   Blue: pLDDT >= 90 (very high confidence)\n",
			"#   Cyan: 70 <= pLDDT < 90 (confident)\n",
			"#   Yellow: 50 <= pLDDT < 70 (low confidence)\n",
			"#   Orange: pLDDT < 50 (very low confidence)\n",
			"\n",
			"from pymol import cmd\n",
			"\n",
			"# Reinitialize and load structure\n",
			"cmd.reinitialize()\n",
			f"cmd.load('{target_pdb}', 'structure')\n",
			"\n",
			"# Show protein as cartoon\n",
			"cmd.hide('everything', 'all')\n",
			"cmd.show('cartoon', 'polymer.protein')\n",
			"\n",
			"# Apply AlphaFold pLDDT coloring (B-factor contains pLDDT)\n",
			"# Very high confidence (pLDDT >= 90): Blue\n",
			"cmd.color('blue', 'polymer.protein and b > 89.999')\n",
			"\n",
			"# Confident (70 <= pLDDT < 90): Cyan\n",
			"cmd.color('cyan', 'polymer.protein and b > 69.000 and b < 90')\n",
			"\n",
			"# Low confidence (50 <= pLDDT < 70): Yellow\n",
			"cmd.color('yellow', 'polymer.protein and b > 49.999 and b < 70')\n",
			"\n",
			"# Very low confidence (pLDDT < 50): Orange\n",
			"cmd.color('orange', 'polymer.protein and b < 50')\n",
			"\n",
			"# Set display preferences\n",
			"cmd.bg_color('white')\n",
			"cmd.set('cartoon_fancy_helices', 1)\n",
			"cmd.set('depth_cue', 0)\n",
			"\n",
			"# Orient and zoom to fit\n",
			"cmd.orient()\n",
			"cmd.zoom('all', buffer=2)\n",
		]

		out.write_text("".join(lines), encoding="utf-8")
		return out


class NGLBuilder:
	"""Generate NGL viewer JSON for pLDDT-colored structure visualization.

	AlphaFold pLDDT color scheme:
	- Blue (#0000FF): pLDDT >= 90 (very high confidence)
	- Cyan (#00FFFF): 70 <= pLDDT < 90 (confident)
	- Yellow (#FFFF00): 50 <= pLDDT < 70 (low confidence)
	- Orange (#FF7F00): pLDDT < 50 (very low confidence)
	"""

	def create(self, post_dir: Path, pdb_file: str) -> Path:
		post_dir.mkdir(parents=True, exist_ok=True)
		out = post_dir / "1.json"

		pdb_basename = os.path.basename(pdb_file)
		# Copy PDB to post_dir for portability
		target_pdb = post_dir / pdb_basename
		try:
			if Path(pdb_file).resolve() != target_pdb.resolve():
				shutil.copy2(pdb_file, target_pdb)
		except Exception as e:
			print(f"Warning: failed to copy PDB to {target_pdb}: {e}")

		# NGL uses bfactor-based coloring with custom color scheme
		# Define pLDDT color scheme for NGL
		payload: Dict = {
			"title": "AlphaFold structure colored by pLDDT",
			"description": "pLDDT confidence coloring: Blue (>=90), Cyan (70-90), Yellow (50-70), Orange (<50)",
			"structures": [
				{
					"file": pdb_basename,
					"rep": "cartoon",
					"selection": "protein",
					"opacity": 1.0,
					"colorScheme": "bfactor",
					"colorScale": "RdYlBu",
					"colorReverse": True,
					"colorDomain": [0, 100],
				}
			],
			"pLDDTColorScheme": {
				"description": "AlphaFold pLDDT confidence color scheme",
				"ranges": [
					{"min": 90, "max": 100, "color": "#0000FF", "label": "Very high confidence"},
					{"min": 70, "max": 90, "color": "#00FFFF", "label": "Confident"},
					{"min": 50, "max": 70, "color": "#FFFF00", "label": "Low confidence"},
					{"min": 0, "max": 50, "color": "#FF7F00", "label": "Very low confidence"},
				],
			},
			"display": {
				"backgroundColor": "#FFFFFF",
				"cameraType": "orthographic",
			},
		}

		out.write_text(json.dumps(payload, indent=2), encoding="utf-8")
		return out

