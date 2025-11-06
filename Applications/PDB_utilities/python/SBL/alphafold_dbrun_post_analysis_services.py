from __future__ import annotations
from dataclasses import dataclass
from pathlib import Path
from typing import Optional, List
import csv
import shutil
import glob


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

