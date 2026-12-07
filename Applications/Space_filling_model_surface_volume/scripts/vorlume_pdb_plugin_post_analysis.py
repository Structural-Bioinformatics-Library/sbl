#!/usr/bin/env python3
from pathlib import Path
from typing import Optional
import argparse
import os

from vorlume_post_analysis_services import (
    XMLExtractor, LogParser, TextWriter, TableWriter, Plotter,
    PDBLocator, VMDBuilder, PyMOLBuilder, NGLBuilder, ChimeraXBuilder, AnalysisData
)


class VorlumePostRunner:
    def __init__(self, output_dir: Path, post_dir: Path, viewer: Optional[str]):
        self.output_dir = output_dir
        self.post_dir = post_dir
        self.viewer = viewer
        self.output_text1_path = post_dir / "outputText1.txt"
        self.output_table1_path = post_dir / "outputTable1.csv"
        self.output_fig1_path = post_dir / "outputFigure1.png"
        self.output_fig2_path = post_dir / "outputFigure2.png"
        # services
        self.xml = XMLExtractor()
        self.logs = LogParser()
        self.text = TextWriter()
        self.table = TableWriter()
        self.plots = Plotter()
        self.pdb = PDBLocator()
        self.vmd = VMDBuilder()
        self.pymol = PyMOLBuilder()
        self.ngl = NGLBuilder()
        self.chimerax = ChimeraXBuilder()

    def run(self) -> None:
        areas, volumes = self.xml.extract(self.output_dir)
        props = self.logs.parse(self.output_dir)
        data = AnalysisData(areas=areas, volumes=volumes, props=props)
        self.text.write(self.output_text1_path, data)
        self.table.write(self.output_table1_path, data)
        self.plots.plot_hist(areas, self.output_fig1_path, "Surface Area", "green")
        self.plots.plot_hist(volumes, self.output_fig2_path, "Volume", "red")
        if self.viewer:
            pdb = self.pdb.find(self.output_dir)
            if pdb:
                v = self.viewer.lower()
                if v == "vmd": self.vmd.create(self.output_dir, self.post_dir, pdb)
                elif v == "pymol": self.pymol.create(self.output_dir, self.post_dir, pdb)
                elif v == "ngl": self.ngl.create(self.output_dir, self.post_dir, pdb)
                elif v == "chimerax": self.chimerax.create(self.output_dir, self.post_dir, pdb)


def main():
    parser = argparse.ArgumentParser(description="Analyze molecular surface/volume data from Vorlume output.")
    parser.add_argument("-d", "--output-dir", required=True, help="Directory containing the volumes.xml files")
    parser.add_argument("-p", "--post-dir", required=True, help="Directory to store post-analysis outputs")
    parser.add_argument("--viewer", choices=["vmd", "pymol", "ngl", "chimerax"], help="Viewer type for visualization files (vmd, pymol, ngl, or chimerax)")

    args = parser.parse_args()
    if not os.path.exists(args.output_dir):
        print(f"Error: Output directory does not exist: {args.output_dir}")
        return 1
    Path(args.post_dir).mkdir(parents=True, exist_ok=True)
    runner = VorlumePostRunner(Path(args.output_dir), Path(args.post_dir), args.viewer)
    runner.run()
    return 0


if __name__ == "__main__":
    exit(main())
