#!/usr/bin/env python3
"""Post-analysis for the BIF (interface finder) GUI.

Thin runner that delegates to service classes (Summary, PDFs, optional viewer)
to align with Vorlume/Intervor post-analysis architecture.
"""

from pathlib import Path
import argparse
import os

from bif_post_analysis_services import (
    SummaryWriter,
    PDFBuilder,
    PDBLocator,
    VMDBuilder,
    PyMOLBuilder,
    NGLBuilder,
    ChimeraXBuilder,
)


class BIFPostRunner:
    def __init__(self, output_dir: Path, post_dir: Path, viewer: str | None = None) -> None:
        self.output_dir = output_dir
        self.post_dir = post_dir
        self.viewer = viewer

        # Services
        self.summary = SummaryWriter()
        self.pdfs = PDFBuilder()
        self.pdb = PDBLocator()
        self.vmd = VMDBuilder()
        self.pymol = PyMOLBuilder()
        self.ngl = NGLBuilder()
        self.chimerax = ChimeraXBuilder()

    def run(self) -> None:
        # Ensure post directory exists
        self.post_dir.mkdir(parents=True, exist_ok=True)

        # Summary text
        self.summary.write(self.output_dir, self.post_dir)

        # PDFs (DOT -> PDF) and titles mapping
        self.pdfs.render(self.output_dir, self.post_dir)

        # Optional viewer artifacts
        if self.viewer:
            pdb_file = self.pdb.find(self.output_dir)
            if not pdb_file:
                print("No PDB file found, cannot prepare visualization files")
            else:
                v = self.viewer.lower()
                if v == "vmd":
                    self.vmd.create(self.output_dir, self.post_dir, pdb_file)
                elif v == "pymol":
                    self.pymol.create(self.output_dir, self.post_dir, pdb_file)
                elif v == "ngl":
                    self.ngl.create(self.output_dir, self.post_dir, pdb_file)
                elif v == "chimerax":
                    self.chimerax.create(self.output_dir, self.post_dir, pdb_file)


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Render interface graphs from DOT files and write a summary."
    )
    parser.add_argument("-d", "--output-dir", required=True, help="Directory containing run outputs")
    parser.add_argument("-p", "--post-dir", required=True, help="Directory to store post-analysis outputs (PDF + TXT)")
    parser.add_argument("--viewer", choices=["vmd", "pymol", "ngl", "chimerax"], help="Viewer type for visualization files (vmd, pymol, ngl, or chimerax)")
    args = parser.parse_args()

    out_dir = Path(args.output_dir)
    if not os.path.exists(out_dir):
        print(f"Error: Output directory does not exist: {out_dir}")
        return 1
    post_dir = Path(args.post_dir)
    post_dir.mkdir(parents=True, exist_ok=True)

    runner = BIFPostRunner(out_dir, post_dir, getattr(args, "viewer", None))
    runner.run()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
