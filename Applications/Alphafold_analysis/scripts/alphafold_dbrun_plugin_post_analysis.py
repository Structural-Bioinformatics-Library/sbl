#!/usr/bin/env python3
from __future__ import annotations
from pathlib import Path
from typing import Optional
import argparse
import os

from alphafold_dbrun_post_analysis_services import (
	AFStats, StatsParser, TextWriter, TableWriter, AssetCopier,
	PDBLocator, AbstraqtRunner, VMDBuilder, PyMOLBuilder, NGLBuilder
)


class AlphaFoldPostRunner:
	"""Post-analysis runner for AlphaFold DB run, mirroring Vorlume's architecture.

	Responsibilities:
	- Parse afstats.csv to build a summary table
	- Copy required artifacts (struct.png and several PDFs) into post directory with expected names
	- Run Abstraqt scoring to generate Abstraqt-scored PDB
	- Generate 3D visualization files showing dual structures (pLDDT + Abstraqt)
	"""

	def __init__(self, output_dir: Path, post_dir: Path, viewer: Optional[str] = None):
		self.output_dir = output_dir
		self.post_dir = post_dir
		self.viewer = viewer

		# Expected outputs consumed by GUI
		self.output_text1_path = post_dir / "outputText1.txt"
		self.output_table1_path = post_dir / "outputTable1.csv"
		self.output_fig1_path = post_dir / "outputFigure1.png"
		self.output_pdf1_path = post_dir / "outputPDF1.pdf"
		self.output_pdf2_path = post_dir / "outputPDF2.pdf"
		self.output_pdf3_path = post_dir / "outputPDF3.pdf"
		self.output_pdf4_path = post_dir / "outputPDF4.pdf"
		self.output_pdf5_path = post_dir / "outputPDF5.pdf"

		# services
		self.stats = StatsParser()
		self.text = TextWriter()
		self.table = TableWriter()
		self.assets = AssetCopier()
		self.pdb_locator = PDBLocator()
		self.abstraqt_runner = AbstraqtRunner()
		self.vmd_builder = VMDBuilder()
		self.pymol_builder = PyMOLBuilder()
		self.ngl_builder = NGLBuilder()

	def run(self) -> None:
		# Determine source directory: prefer perfile-gen-arity/ if it exists
		src_dir = self.output_dir / "perfile-gen-arity"
		if not src_dir.exists() or not src_dir.is_dir():
			src_dir = self.output_dir

		# Parse stats (best-effort)
		data: Optional[AFStats] = self.stats.parse(src_dir)

		# Ensure post dir exists
		self.post_dir.mkdir(parents=True, exist_ok=True)

		# Write text report
		self.text.write(self.output_text1_path, data)

		# Write table (fallback to minimal if data is None)
		self.table.write(self.output_table1_path, data)

		# Copy artifacts into expected names (search in src_dir)
		self.assets.copy_first_match(src_dir, "*struct.png", self.output_fig1_path)
		self.assets.copy_first_match(src_dir, "*UFcc--pLDDT.pdf", self.output_pdf1_path)
		self.assets.copy_first_match(src_dir, "*UFpd--pLDDT.pdf", self.output_pdf2_path)
		self.assets.copy_first_match(src_dir, "*UFcc--arity*.pdf", self.output_pdf3_path)
		self.assets.copy_first_match(src_dir, "*UFpd--arity*.pdf", self.output_pdf4_path)
		self.assets.copy_first_match(src_dir, "*UFpLDDT-pvalues-scatter.pdf", self.output_pdf5_path)

		# Write PDF titles mapping for GUI viewers
		try:
			pdftitles_path = self.post_dir / "pdftitles.txt"
			titles = []
			if self.output_pdf1_path.exists():
				titles.append(f"{self.output_pdf1_path.name}: UFcc - pLDDT")
			if self.output_pdf2_path.exists():
				titles.append(f"{self.output_pdf2_path.name}: UFpd - pLDDT")
			if self.output_pdf3_path.exists():
				titles.append(f"{self.output_pdf3_path.name}: UFcc - arity")
			if self.output_pdf4_path.exists():
				titles.append(f"{self.output_pdf4_path.name}: UFpd - arity")
			if self.output_pdf5_path.exists():
				titles.append(f"{self.output_pdf5_path.name}: Pvalue of Connected Components")
			if titles:
				pdftitles_path.write_text("\n".join(titles) + "\n", encoding="utf-8")
		except Exception as e:
			print(f"Warning: failed to write pdftitles.txt: {e}")

		# Generate visualization files for the requested viewer
		# First, locate the PDB file
		pdb_file = self.pdb_locator.find(src_dir)
		if not pdb_file:
			# Try the original output_dir as well
			pdb_file = self.pdb_locator.find(self.output_dir)

		if pdb_file:
			# Run Abstraqt scoring to generate Abstraqt-scored PDB
			abstraqt_pdb: Optional[str] = None
			try:
				# Generate output filename for Abstraqt-scored PDB
				pdb_basename = os.path.basename(pdb_file)
				pdb_name = os.path.splitext(pdb_basename)[0]
				abstraqt_output = self.post_dir / f"{pdb_name}_abstraqt.pdb"
				
				if self.abstraqt_runner.run(pdb_file, abstraqt_output):
					abstraqt_pdb = str(abstraqt_output)
					print(f"Generated Abstraqt-scored PDB: {abstraqt_pdb}")
				else:
					print("Warning: Abstraqt scoring did not produce output")
			except Exception as e:
				print(f"Warning: Abstraqt scoring failed: {e}")

			# Generate visualization files (dual structure: pLDDT + Abstraqt)
			try:
				if self.viewer == "vmd":
					self.vmd_builder.create(self.post_dir, pdb_file, abstraqt_pdb)
				elif self.viewer == "pymol":
					self.pymol_builder.create(self.post_dir, pdb_file, abstraqt_pdb)
				elif self.viewer == "ngl":
					self.ngl_builder.create(self.post_dir, pdb_file, abstraqt_pdb)
				else:
					# Generate all visualization files by default
					self.vmd_builder.create(self.post_dir, pdb_file, abstraqt_pdb)
					self.pymol_builder.create(self.post_dir, pdb_file, abstraqt_pdb)
					self.ngl_builder.create(self.post_dir, pdb_file, abstraqt_pdb)
			except Exception as e:
				print(f"Warning: failed to create visualization file: {e}")
		else:
			print("Warning: No PDB file found for visualization")


def main() -> int:
	parser = argparse.ArgumentParser(description="Post-analysis for AlphaFold DB run outputs")
	parser.add_argument("-d", "--output-dir", required=True, help="Directory containing AlphaFold DB run outputs")
	parser.add_argument("-p", "--post-dir", required=True, help="Directory to store post-analysis outputs")
	parser.add_argument("--viewer", choices=["vmd", "pymol", "ngl"], help="Viewer type for visualization files (vmd, pymol, or ngl)")

	args = parser.parse_args()
	if not os.path.exists(args.output_dir):
		print(f"Error: Output directory does not exist: {args.output_dir}")
		return 1

	post_dir = Path(args.post_dir)
	post_dir.mkdir(parents=True, exist_ok=True)
	runner = AlphaFoldPostRunner(Path(args.output_dir), post_dir, args.viewer)
	runner.run()
	return 0


if __name__ == "__main__":
	raise SystemExit(main())

