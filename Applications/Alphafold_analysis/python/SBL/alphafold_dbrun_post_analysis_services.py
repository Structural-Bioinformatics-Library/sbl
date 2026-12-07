from __future__ import annotations
from dataclasses import dataclass
from pathlib import Path
from typing import Optional, List, Dict

from vmd_to_chimerax import convert_post_dir  # Core/Molecular_viewers: VMD scene -> ChimeraX script
import csv
import shutil
import glob
import json
import os
import subprocess
import sys


@dataclass
class AFStats:
	name: str
	num_aa: int
	# Arity-based statistics
	q25: float
	ar25: int
	cdf25: float
	q75: float
	ar75: int
	cdf75: float
	NCC_max_arity: int
	# pLDDT-based statistics
	FPCP: float
	meanP: float
	persH: float
	t0dot025: float
	PLM0dot025: int
	t0dot05: float
	PLM0dot05: int
	t0dot15: float
	PLM0dot15: int
	NCC_max_pLDDT: int
	# Abstraqt-based statistics
	FPCP_A: Optional[float] = None
	meanA: Optional[float] = None
	persH_A: Optional[float] = None
	NCC_max_A: Optional[int] = None
	# Abstraqt score summary statistics
	minA_score: Optional[float] = None
	meanA_score: Optional[float] = None
	medianA_score: Optional[float] = None
	maxA_score: Optional[float] = None


class StatsParser:
	"""Parse *afstats.csv into AFStats dataclass.

	Expects a header like:
	name,num_aa,q25,ar25,cdf25,q75,ar75,cdf75,NCC_max_arity,FPCP,meanP,persH,t0dot025,PLM0dot025,t0dot05,PLM0dot05,t0dot15,PLM0dot15,NCC_max_pLDDT,FPCP_A,meanA,persH_A,NCC_max_A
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
			
			# Parse Abstraqt fields (may be NA or missing)
			def parse_optional_float(val: str) -> Optional[float]:
				if val.strip().upper() == "NA" or val.strip() == "":
					return None
				return float(val)
			
			# Map by index: new order with Abstraqt at end
			return AFStats(
				name=data[0],
				num_aa=int(float(data[1])),
				# Arity-based statistics
				q25=float(data[2]),
				ar25=int(float(data[3])),
				cdf25=float(data[4]),
				q75=float(data[5]),
				ar75=int(float(data[6])),
				cdf75=float(data[7]),
				NCC_max_arity=int(float(data[8])),
				# pLDDT-based statistics
				FPCP=float(data[9]),
				meanP=float(data[10]),
				persH=float(data[11]),
				t0dot025=float(data[12]),
				PLM0dot025=int(float(data[13])),
				t0dot05=float(data[14]),
				PLM0dot05=int(float(data[15])),
				t0dot15=float(data[16]),
				PLM0dot15=int(float(data[17])),
				NCC_max_pLDDT=int(float(data[18])),
				# Abstraqt-based statistics
				FPCP_A=parse_optional_float(data[19]) if len(data) > 19 else None,
				meanA=parse_optional_float(data[20]) if len(data) > 20 else None,
				persH_A=parse_optional_float(data[21]) if len(data) > 21 else None,
				NCC_max_A=int(float(data[22])) if len(data) > 22 and data[22].strip().upper() != "NA" and data[22].strip() != "" else None,
				# Abstraqt score summary statistics
				minA_score=parse_optional_float(data[23]) if len(data) > 23 else None,
				meanA_score=parse_optional_float(data[24]) if len(data) > 24 else None,
				medianA_score=parse_optional_float(data[25]) if len(data) > 25 else None,
				maxA_score=parse_optional_float(data[26]) if len(data) > 26 else None,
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
				# General
				("Sequence Length", stats.num_aa, "aa", "Number of amino acids"),
				("", "", "", ""),  # Separator
				# === Arity-based statistics ===
				("--- Arity-based Statistics ---", "", "", ""),
				("q25", f"{stats.q25:.2f}", "", "First quartile (25th percentile)"),
				("ar25", stats.ar25, "", "Arity at 25th percentile"),
				("cdf25", f"{stats.cdf25:.2f}", "", "CDF value at 25th percentile"),
				("q75", f"{stats.q75:.2f}", "", "Third quartile (75th percentile)"),
				("ar75", stats.ar75, "", "Arity at 75th percentile"),
				("cdf75", f"{stats.cdf75:.2f}", "", "CDF value at 75th percentile"),
				("max NCC arity", stats.NCC_max_arity, "", "max num. CC for arity"),
				("", "", "", ""),  # Separator
				# === pLDDT-based statistics ===
				("--- pLDDT-based Statistics ---", "", "", ""),
				("pers. expectation", f"{stats.meanP:.3f}", "", "persistence expectation"),
				("FPCP", f"{stats.FPCP:.4f}", "", "Fraction of Positive Critical Points"),
				("pers. entropy", f"{stats.persH:.4f}", "", "persistence entropy"),
				("t=0.025", f"{stats.t0dot025:.3f}", "", "Persistence threshold 0.025"),
				("PLM 0.025", stats.PLM0dot025, "", "Persistent Local Maxima at t=0.025"),
				("t=0.05", f"{stats.t0dot05:.3f}", "", "Persistence threshold 0.05"),
				("PLM 0.05", stats.PLM0dot05, "", "Persistent Local Maxima at t=0.05"),
				("t=0.15", f"{stats.t0dot15:.3f}", "", "Persistence threshold 0.15"),
				("PLM 0.15", stats.PLM0dot15, "", "Persistent Local Maxima at t=0.15"),
				("max NCC pLDDT", stats.NCC_max_pLDDT, "", "max num. CC for pLDDT"),
				("", "", "", ""),  # Separator
				# === Abstraqt-based statistics ===
				("--- Abstraqt-based Statistics ---", "", "", ""),
				("pers. expectation", f"{stats.meanA:.3f}" if stats.meanA is not None else "N/A", "", "persistence expectation"),
				("FPCP", f"{stats.FPCP_A:.4f}" if stats.FPCP_A is not None else "N/A", "", "Fraction of Positive Critical Points (Abstraqt)"),
				("pers. entropy", f"{stats.persH_A:.4f}" if stats.persH_A is not None else "N/A", "", "persistence entropy"),
				("max NCC Abstraqt", stats.NCC_max_A if stats.NCC_max_A is not None else "N/A", "", "max num. CC for Abstraqt"),
				("", "", "", ""),  # Separator
				("--- Abstraqt Score Summary ---", "", "", ""),
				("min Abstraqt score", f"{stats.minA_score:.3f}" if stats.minA_score is not None else "N/A", "", "Minimum Abstraqt score across residues"),
				("mean Abstraqt score", f"{stats.meanA_score:.3f}" if stats.meanA_score is not None else "N/A", "", "Mean Abstraqt score across residues"),
				("median Abstraqt score", f"{stats.medianA_score:.3f}" if stats.medianA_score is not None else "N/A", "", "Median Abstraqt score across residues"),
				("max Abstraqt score", f"{stats.maxA_score:.3f}" if stats.maxA_score is not None else "N/A", "", "Maximum Abstraqt score across residues"),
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


class BoundingBoxCalculator:
	"""Calculate bounding box dimensions of a protein structure from PDB file."""

	def __init__(self, gap: float = 10.0):
		"""Initialize with gap distance between structures.
		
		Args:
			gap: Additional gap (in Angstroms) to add between structures. Default is 10.
		"""
		self.gap = gap

	def calculate(self, pdb_file: str) -> tuple[float, float, float]:
		"""Calculate bounding box dimensions (width, height, depth) of protein.
		
		Args:
			pdb_file: Path to PDB file
			
		Returns:
			Tuple of (width, height, depth) in Angstroms
		"""
		min_x = min_y = min_z = float('inf')
		max_x = max_y = max_z = float('-inf')
		
		try:
			with open(pdb_file, "r", encoding="utf-8", errors="ignore") as f:
				for line in f:
					if (line.startswith("ATOM") or line.startswith("HETATM")) and len(line) >= 54:
						try:
							x = float(line[30:38].strip())
							y = float(line[38:46].strip())
							z = float(line[46:54].strip())
							min_x, max_x = min(min_x, x), max(max_x, x)
							min_y, max_y = min(min_y, y), max(max_y, y)
							min_z, max_z = min(min_z, z), max(max_z, z)
						except ValueError:
							continue
		except Exception:
			# Return default dimensions if file cannot be read
			return (100.0, 100.0, 100.0)
		
		# Handle empty or invalid PDB
		if min_x == float('inf'):
			return (100.0, 100.0, 100.0)
		
		width = max_x - min_x
		height = max_y - min_y
		depth = max_z - min_z
		
		return (width, height, depth)

	def get_separation_distance(self, pdb_file: str) -> float:
		"""Calculate the separation distance for side-by-side view.
		
		Uses the maximum edge length of the bounding box plus the gap.
		
		Args:
			pdb_file: Path to PDB file
			
		Returns:
			Separation distance in Angstroms
		"""
		width, height, depth = self.calculate(pdb_file)
		max_dimension = max(width, height, depth)
		return max_dimension + self.gap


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


class AbstraqtRunner:
	"""Run sbl-alphafold-abstraqt.py to generate Abstraqt-scored PDB file."""

	def __init__(self):
		"""Initialize the Abstraqt runner."""
		self._script_path: Optional[Path] = None
		self._weights_path: Optional[Path] = None
		self._reliability_path: Optional[Path] = None

	def _find_resources(self) -> bool:
		"""Locate the Abstraqt script and weight files (installed by cmake)."""
		# Find script in PATH (installed by cmake)
		import shutil as sh
		script_in_path = sh.which("sbl-alphafold-abstraqt.py")
		if script_in_path:
			self._script_path = Path(script_in_path)
			# Weight files are installed in the same directory as the script
			scripts_dir = self._script_path.parent
			self._weights_path = scripts_dir / "parameters" / "abstraqt.joblib.gz"
			self._reliability_path = scripts_dir / "parameters" / "reliability.txt"
			if self._weights_path.exists() and self._reliability_path.exists():
				return True

		return False

	def run(self, input_pdb: str, output_pdb: Path) -> bool:
		"""Run Abstraqt scoring on input PDB and write to output_pdb.
		
		Args:
			input_pdb: Path to input PDB file (with pLDDT in B-factor)
			output_pdb: Path for output PDB file (with Abstraqt score in B-factor)
			
		Returns:
			True if successful, False otherwise.
		"""
		if not self._find_resources():
			print("Warning: Could not find Abstraqt resources (script/weights/reliability)")
			return False

		try:
			cmd = [
				sys.executable,
				str(self._script_path),
				"--wpath", str(self._weights_path),
				"-f", input_pdb,
				"--apath", str(self._reliability_path),
				"--outpath", str(output_pdb)
			]
			
			result = subprocess.run(
				cmd,
				timeout=300  # 5 minute timeout
			)
			
			if result.returncode != 0:
				print(f"Warning: Abstraqt scoring failed with return code {result.returncode}")
				return False
				
			return output_pdb.exists()
			
		except subprocess.TimeoutExpired:
			print("Warning: Abstraqt scoring timed out")
			return False
		except Exception as e:
			print(f"Warning: Abstraqt scoring failed: {e}")
			return False


class VMDBuilder:
	"""Generate VMD script for dual structure visualization: pLDDT and Abstraqt.

	Structure 1 (left): pLDDT coloring scheme:
	- Blue: pLDDT >= 90 (very high confidence)
	- Cyan: 70 <= pLDDT < 90 (confident)
	- Yellow: 50 <= pLDDT < 70 (low confidence)
	- Orange: pLDDT < 50 (very low confidence)
	
	Structure 2 (right): Abstraqt score coloring (gradient)
	"""

	def __init__(self, gap: float = 10.0):
		"""Initialize with gap distance between structures.
		
		Args:
			gap: Additional gap (in Angstroms) to add between structures. Default is 10.
		"""
		self._bbox_calc = BoundingBoxCalculator(gap=gap)

	def create(self, post_dir: Path, pdb_file: str, abstraqt_pdb: Optional[str] = None) -> Path:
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

		# Handle Abstraqt PDB
		abstraqt_basename = None
		target_abstraqt = None
		if abstraqt_pdb and os.path.exists(abstraqt_pdb):
			abstraqt_basename = os.path.basename(abstraqt_pdb)
			target_abstraqt = post_dir / abstraqt_basename
			try:
				if Path(abstraqt_pdb).resolve() != target_abstraqt.resolve():
					shutil.copy2(abstraqt_pdb, target_abstraqt)
			except Exception as e:
				print(f"Warning: failed to copy Abstraqt PDB to {target_abstraqt}: {e}")
				target_abstraqt = None

		lines = [
			"# VMD script for AlphaFold dual structure visualization\n",
			"# Structure 1 (left): colored by pLDDT\n",
			"# Structure 2 (right): colored by Abstraqt score\n",
			"\n",
			"# Set display settings\n",
			"display projection orthographic\n",
			"display depthcue off\n",
			"axes location off\n",
			"color Display Background white\n",
			"\n",
			"# ============================================\n",
			"# Structure 1: pLDDT coloring (original PDB)\n",
			"# ============================================\n",
			f"mol load pdb {target_pdb}\n",
			"set mol_plddt [molinfo top]\n",
			"mol rename $mol_plddt \"pLDDT\"\n",
			"\n",
			"# Delete default representation\n",
			"mol delrep 0 $mol_plddt\n",
			"\n",
			"# pLDDT color scheme\n",
			"# Very high confidence (pLDDT >= 90): Blue\n",
			"mol representation NewCartoon 0.300000 10.000000 4.100000 0\n",
			"mol selection {protein and beta >= 90}\n",
			"mol color ColorID 0\n",
			"mol addrep $mol_plddt\n",
			"\n",
			"# Confident (70 <= pLDDT < 90): Cyan\n",
			"mol representation NewCartoon 0.300000 10.000000 4.100000 0\n",
			"mol selection {protein and beta >= 70 and beta < 90}\n",
			"mol color ColorID 10\n",
			"mol addrep $mol_plddt\n",
			"\n",
			"# Low confidence (50 <= pLDDT < 70): Yellow\n",
			"mol representation NewCartoon 0.300000 10.000000 4.100000 0\n",
			"mol selection {protein and beta >= 50 and beta < 70}\n",
			"mol color ColorID 4\n",
			"mol addrep $mol_plddt\n",
			"\n",
			"# Very low confidence (pLDDT < 50): Orange\n",
			"mol representation NewCartoon 0.300000 10.000000 4.100000 0\n",
			"mol selection {protein and beta < 50}\n",
			"mol color ColorID 3\n",
			"mol addrep $mol_plddt\n",
			"\n",
		]

		# Add Abstraqt structure if available
		if target_abstraqt:
			# Calculate separation distance based on bounding box
			separation = self._bbox_calc.get_separation_distance(pdb_file)
			half_sep = separation / 2.0
			
			# First, center the pLDDT structure at origin, then move left
			lines.extend([
				"# Center pLDDT structure at origin first, then translate left\n",
				f"# Half separation distance: {half_sep:.1f} Angstroms\n",
				"set sel_plddt [atomselect $mol_plddt all]\n",
				"set center_plddt [measure center $sel_plddt]\n",
				"set cx [lindex $center_plddt 0]\n",
				"set cy [lindex $center_plddt 1]\n",
				"set cz [lindex $center_plddt 2]\n",
				"# Move to origin, then left by half_sep\n",
				f"$sel_plddt moveby [list [expr {{-$cx - {half_sep:.1f}}}] [expr {{-$cy}}] [expr {{-$cz}}]]\n",
				"$sel_plddt delete\n",
				"\n",
			])
			
			lines.extend([
				"# ============================================\n",
				"# Structure 2: Abstraqt score coloring\n",
				"# ============================================\n",
				f"mol load pdb {target_abstraqt}\n",
				"set mol_abstraqt [molinfo top]\n",
				"mol rename $mol_abstraqt \"Abstraqt\"\n",
				"\n",
				"# Delete default representation\n",
				"mol delrep 0 $mol_abstraqt\n",
				"\n",
				"# Abstraqt score gradient (B-factor contains Abstraqt score)\n",
				"# Using BWR (blue-white-red) color scale for Abstraqt\n",
				"mol representation NewCartoon 0.300000 10.000000 4.100000 0\n",
				"mol selection {protein}\n",
				"mol color Beta\n",
				"mol addrep $mol_abstraqt\n",
				"# Set color scale range (must be after addrep)\n",
				"set abstraqt_rep [expr [molinfo $mol_abstraqt get numreps] - 1]\n",
				"mol scaleminmax $mol_abstraqt $abstraqt_rep 0 100\n",
				"\n",
				"# Center Abstraqt structure at origin, then translate right\n",
				f"# Separation distance: max bounding box dimension + gap = {separation:.1f} Angstroms\n",
				"set sel [atomselect $mol_abstraqt all]\n",
				"set center_abstraqt [measure center $sel]\n",
				"set ax [lindex $center_abstraqt 0]\n",
				"set ay [lindex $center_abstraqt 1]\n",
				"set az [lindex $center_abstraqt 2]\n",
				"# Move to origin, then right by half_sep\n",
				f"$sel moveby [list [expr {{-$ax + {half_sep:.1f}}}] [expr {{-$ay}}] [expr {{-$az}}]]\n",
				"$sel delete\n",
				"\n",
			])

		# lines.extend([
		# 	"# Reset view\n",
		# 	"display resetview\n",
		# ])

		out.write_text("".join(lines), encoding="utf-8")
		return out


class PyMOLBuilder:
	"""Generate PyMOL script for dual structure visualization: pLDDT and Abstraqt.

	Structure 1 (left): pLDDT coloring scheme:
	- Blue: pLDDT >= 90 (very high confidence)
	- Cyan: 70 <= pLDDT < 90 (confident)
	- Yellow: 50 <= pLDDT < 70 (low confidence)
	- Orange: pLDDT < 50 (very low confidence)
	
	Structure 2 (right): Abstraqt score coloring (gradient)
	"""

	def __init__(self, gap: float = 10.0):
		"""Initialize with gap distance between structures.
		
		Args:
			gap: Additional gap (in Angstroms) to add between structures. Default is 10.
		"""
		self._bbox_calc = BoundingBoxCalculator(gap=gap)

	def create(self, post_dir: Path, pdb_file: str, abstraqt_pdb: Optional[str] = None) -> Path:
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

		# Handle Abstraqt PDB
		abstraqt_basename = None
		target_abstraqt = None
		if abstraqt_pdb and os.path.exists(abstraqt_pdb):
			abstraqt_basename = os.path.basename(abstraqt_pdb)
			target_abstraqt = post_dir / abstraqt_basename
			try:
				if Path(abstraqt_pdb).resolve() != target_abstraqt.resolve():
					shutil.copy2(abstraqt_pdb, target_abstraqt)
			except Exception as e:
				print(f"Warning: failed to copy Abstraqt PDB to {target_abstraqt}: {e}")
				target_abstraqt = None

		lines = [
			"# PyMOL script for AlphaFold dual structure visualization\n",
			"# Structure 1 (left): colored by pLDDT\n",
			"# Structure 2 (right): colored by Abstraqt score\n",
			"\n",
			"from pymol import cmd\n",
			"\n",
			"# Reinitialize PyMOL\n",
			"cmd.reinitialize()\n",
			"\n",
			"# ============================================\n",
			"# Structure 1: pLDDT coloring (original PDB)\n",
			"# ============================================\n",
			f"cmd.load('{target_pdb}', 'plddt_structure')\n",
			"\n",
			"# Show protein as cartoon\n",
			"cmd.hide('everything', 'plddt_structure')\n",
			"cmd.show('cartoon', 'plddt_structure and polymer.protein')\n",
			"\n",
			"# Apply AlphaFold pLDDT coloring (B-factor contains pLDDT)\n",
			"# Very high confidence (pLDDT >= 90): Blue\n",
			"cmd.color('blue', 'plddt_structure and polymer.protein and b > 89.999')\n",
			"\n",
			"# Confident (70 <= pLDDT < 90): Cyan\n",
			"cmd.color('cyan', 'plddt_structure and polymer.protein and b > 69.000 and b < 90')\n",
			"\n",
			"# Low confidence (50 <= pLDDT < 70): Yellow\n",
			"cmd.color('yellow', 'plddt_structure and polymer.protein and b > 49.999 and b < 70')\n",
			"\n",
			"# Very low confidence (pLDDT < 50): Orange\n",
			"cmd.color('orange', 'plddt_structure and polymer.protein and b < 50')\n",
			"\n",
		]

		# Add Abstraqt structure if available
		if target_abstraqt:
			# Calculate separation distance based on bounding box
			separation = self._bbox_calc.get_separation_distance(pdb_file)
			lines.extend([
				"# ============================================\n",
				"# Structure 2: Abstraqt score coloring\n",
				"# ============================================\n",
				f"cmd.load('{target_abstraqt}', 'abstraqt_structure')\n",
				"\n",
				"# Show protein as cartoon\n",
				"cmd.hide('everything', 'abstraqt_structure')\n",
				"cmd.show('cartoon', 'abstraqt_structure and polymer.protein')\n",
				"\n",
				"# Color by Abstraqt score (in B-factor) using spectrum\n",
				"# Red (low) to White (mid) to Blue (high)\n",
				"cmd.spectrum('b', 'red_white_blue', 'abstraqt_structure and polymer.protein', minimum=0, maximum=100)\n",
				"\n",
				f"# Translate Abstraqt structure to the right for side-by-side view\n",
				f"# Separation distance: max bounding box dimension + gap = {separation:.1f} Angstroms\n",
				f"cmd.translate([{separation:.1f}, 0, 0], 'abstraqt_structure')\n",
				"\n",
			])

		lines.extend([
			"# Set display preferences\n",
			"cmd.bg_color('white')\n",
			"cmd.set('cartoon_fancy_helices', 1)\n",
			"cmd.set('depth_cue', 0)\n",
			"\n",
			"# Orient and zoom to fit both structures\n",
			"cmd.orient('all')\n",
			"cmd.zoom('all', buffer=5)\n",
		])

		out.write_text("".join(lines), encoding="utf-8")
		return out


class ChimeraXBuilder:
	"""Write post/1_chimerax.py from post/1.vmd: the ChimeraX plugin shows the scene of the VMD plugin: the VMD script is written as for the VMD
	viewer, then converted (see vmd_to_chimerax; each VMD molecule becomes a ChimeraX model).

	Open the result in ChimeraX with: open 1_chimerax.py
	"""

	def create(self, post_dir: Path, pdb_file: str, abstraqt_pdb: Optional[str] = None):
		VMDBuilder().create(post_dir, pdb_file, abstraqt_pdb)
		return convert_post_dir(post_dir)


class NGLBuilder:
	"""Generate NGL viewer JSON for dual structure visualization: pLDDT and Abstraqt.

	Structure 1: pLDDT coloring scheme:
	- Blue (#0000FF): pLDDT >= 90 (very high confidence)
	- Cyan (#00FFFF): 70 <= pLDDT < 90 (confident)
	- Yellow (#FFFF00): 50 <= pLDDT < 70 (low confidence)
	- Orange (#FF7F00): pLDDT < 50 (very low confidence)
	
	Structure 2: Abstraqt score coloring (red-white-blue gradient, red=low, blue=high)
	"""

	def __init__(self, gap: float = 10.0):
		"""Initialize with gap distance between structures.
		
		Args:
			gap: Additional gap (in Angstroms) to add between structures. Default is 10.
		"""
		self._bbox_calc = BoundingBoxCalculator(gap=gap)

	@staticmethod
	def _translate_pdb_coordinates(src_pdb: Path, dst_pdb: Path, tx: float, ty: float, tz: float) -> bool:
		"""Translate all ATOM/HETATM coordinates in a PDB file by (tx, ty, tz).
		
		Args:
			src_pdb: Source PDB file path
			dst_pdb: Destination PDB file path  
			tx, ty, tz: Translation offsets in Angstroms
			
		Returns:
			True if successful, False otherwise
		"""
		try:
			with open(src_pdb, "r", encoding="utf-8", errors="ignore") as f:
				lines = f.readlines()
		except Exception:
			return False

		out_lines: List[str] = []
		for line in lines:
			if (line.startswith("ATOM") or line.startswith("HETATM")) and len(line) >= 54:
				try:
					x = float(line[30:38].strip()) + tx
					y = float(line[38:46].strip()) + ty
					z = float(line[46:54].strip()) + tz
					newline = (
						line[:30]
						+ f"{x:8.3f}{y:8.3f}{z:8.3f}"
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
			return True
		except Exception:
			return False

	def create(self, post_dir: Path, pdb_file: str, abstraqt_pdb: Optional[str] = None) -> Path:
		post_dir.mkdir(parents=True, exist_ok=True)
		out = post_dir / "1.json"

		# Calculate separation distance based on bounding box
		separation = self._bbox_calc.get_separation_distance(pdb_file)
		half_separation = separation / 2.0

		pdb_basename = os.path.basename(pdb_file)
		# Copy PDB to post_dir for portability (translated left for side-by-side)
		target_pdb = post_dir / pdb_basename
		try:
			if Path(pdb_file).resolve() != target_pdb.resolve():
				# Translate pLDDT structure to the left (-half_separation on x-axis)
				if not self._translate_pdb_coordinates(Path(pdb_file), target_pdb, -half_separation, 0, 0):
					# Fallback to simple copy if translation fails
					shutil.copy2(pdb_file, target_pdb)
		except Exception as e:
			print(f"Warning: failed to copy PDB to {target_pdb}: {e}")

		# Handle Abstraqt PDB (translated right for side-by-side)
		abstraqt_basename = None
		target_abstraqt = None
		if abstraqt_pdb and os.path.exists(abstraqt_pdb):
			abstraqt_basename = os.path.basename(abstraqt_pdb)
			target_abstraqt = post_dir / abstraqt_basename
			try:
				if Path(abstraqt_pdb).resolve() != target_abstraqt.resolve():
					# Translate Abstraqt structure to the right (+half_separation on x-axis)
					if not self._translate_pdb_coordinates(Path(abstraqt_pdb), target_abstraqt, half_separation, 0, 0):
						# Fallback to simple copy if translation fails
						shutil.copy2(abstraqt_pdb, target_abstraqt)
			except Exception as e:
				print(f"Warning: failed to copy Abstraqt PDB to {target_abstraqt}: {e}")
				target_abstraqt = None

		# Build structures list
		structures = [
			{
				"file": pdb_basename,
				"name": "pLDDT Structure",
				"rep": "cartoon",
				"selection": "protein",
				"opacity": 1.0,
				"visible": True,
				"colorScheme": "bfactor",
				"colorScale": "RdYlBu",
				"colorReverse": True,
				"colorDomain": [0, 100],
			}
		]

		# Add Abstraqt structure if available
		if target_abstraqt and abstraqt_basename:
			structures.append({
				"file": abstraqt_basename,
				"name": "Abstraqt Structure",
				"rep": "cartoon",
				"selection": "protein",
				"opacity": 1.0,
				"visible": True,
				"colorScheme": "bfactor",
				"colorScale": "bwr",  # Blue-White-Red for Abstraqt (reversed: red=low, blue=high)
				"colorReverse": True,  # Reverse so red=low, blue=high
				"colorDomain": [0, 100],
			})

		# Build payload
		payload: Dict = {
			"title": "AlphaFold dual structure visualization: pLDDT and Abstraqt",
			"description": "Left: pLDDT confidence coloring, Right: Abstraqt score coloring",
			"structures": structures,
			"colorSchemes": {
				"pLDDT": {
					"description": "AlphaFold pLDDT confidence color scheme",
					"ranges": [
						{"min": 90, "max": 100, "color": "#0000FF", "label": "Very high confidence"},
						{"min": 70, "max": 90, "color": "#00FFFF", "label": "Confident"},
						{"min": 50, "max": 70, "color": "#FFFF00", "label": "Low confidence"},
						{"min": 0, "max": 50, "color": "#FF7F00", "label": "Very low confidence"},
					],
				},
				"Abstraqt": {
					"description": "Abstraqt score gradient (Red=low, White=mid, Blue=high)",
					"gradient": ["#FF0000", "#FFFFFF", "#0000FF"],
					"domain": [0, 50, 100],
				},
			},
			"display": {
				"backgroundColor": "#FFFFFF",
				"cameraType": "orthographic",
			},
		}

		out.write_text(json.dumps(payload, indent=2), encoding="utf-8")
		return out

