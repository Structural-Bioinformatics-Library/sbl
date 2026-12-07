#!/usr/bin/env python3
"""Post-analysis for SBL Intervor ABW atomic output.

Process results produced by the SBL Intervor ABW atomic application: parse
logs and XML to extract interface information, produce readable summaries and
structured CSV tables, and optionally prepare viewer files (VMD/PyMOL/NGL).

Highlights
----------
- Interface strings: parse the run command from logs and generate amino-acid
    interface strings for each chain; optionally re-wrap to a custom width.
- Statistics summary: extract AB, AW-BW (mediated), and ABW (tricolor)
    interface statistics from logs, including connected component counts and
    particle distributions.
- Structured CSV output: use SBL.PALSE to read ``interfaces.xml`` and emit
    [Property, Value, Unit, Tooltip] rows suitable for GUI tables with row
    tooltips.
- Multi-format artifacts: write text and CSV for analysis; prepare VMD,
    PyMOL, or NGL visualization assets on request.

Inputs
------
- Output directory (-d/--output-dir) containing Intervor-generated XML/logs
    and optional visualization assets.
- Post directory (-p/--post-dir) to write post-analysis outputs.
- Optional wrap width (-w/--wrap-width) for formatting interface strings.
- Optional --viewer among {``vmd``, ``pymol``, ``ngl``, ``chimerax``} to emit viewer files.

Outputs (under post-dir)
------------------------
- ``outputText1.txt``: interface strings (optionally re-wrapped).
- ``outputText2.txt``: parsed statistics summary from logs.
- ``outputTable1.csv``: CSV table with units and tooltips (GUI-friendly).
- Viewer files as requested: ``1.vmd``, ``1.py``, and/or ``1.json`` (+ PDB copy).

Notes
-----
- SBL.PALSE is optional. When missing, XML-derived metrics are skipped and an
    explanatory CSV row is written to keep the table schema consistent.
- CSV tooltips are intended to be consumed by GUI generators that decorate the
    first column with an info icon.

Typical usage
-------------
python intervor_abw_atomic_plugin_post_analysis.py -d /path/to/output -p /path/to/post
python intervor_abw_atomic_plugin_post_analysis.py -d /path/to/output -p /path/to/post -w 80 --viewer vmd
"""

import argparse
import os
import warnings
from pathlib import Path
from typing import Optional

from intervor_post_analysis_services import (
    InterfaceStringWriter,
    SummaryWriter,
    TableWriter,
    PDBLocator,
    VMDBuilder,
    PyMOLBuilder,
    NGLBuilder,
    ChimeraXBuilder,
)


class IntervorPostRunner:
    def __init__(self, output_dir: Path, post_dir: Path, viewer: Optional[str], wrap_width: Optional[int] = None):
        self.output_dir = output_dir
        self.post_dir = post_dir
        self.viewer = viewer
        self.wrap_width = wrap_width

        # Expected artifacts locations (for quick reference)
        self.output_text1_path = post_dir / "outputText1.txt"
        self.output_text2_path = post_dir / "outputText2.txt"
        self.output_table1_path = post_dir / "outputTable1.csv"

    def run(self) -> None:
        # Ensure post directory exists
        self.post_dir.mkdir(parents=True, exist_ok=True)

        # Instantiate services
        iface = InterfaceStringWriter()
        summary = SummaryWriter()
        table = TableWriter()
        pdb_locator = PDBLocator()
        vmd = VMDBuilder()
        pymol = PyMOLBuilder()
        ngl = NGLBuilder()
        chimerax = ChimeraXBuilder()

        # Core artifacts
        iface.write(self.output_dir, self.post_dir, self.wrap_width)
        summary.write(self.output_dir, self.post_dir)
        table.write(self.output_dir, self.post_dir)

        # Optional viewer artifacts
        if self.viewer:
            pdb_file = pdb_locator.find(self.output_dir)
            if not pdb_file:
                print("No PDB file found, cannot prepare visualization files")
            else:
                v = self.viewer.lower()
                if v == "vmd":
                    vmd.create(self.output_dir, self.post_dir, pdb_file)
                elif v == "pymol":
                    pymol.create(self.output_dir, self.post_dir, pdb_file)
                elif v == "ngl":
                    ngl.create(self.output_dir, self.post_dir, pdb_file)
                elif v == "chimerax":
                    chimerax.create(self.output_dir, self.post_dir, pdb_file)
                else:
                    print(f"Viewer {self.viewer} not yet supported for intervor analysis")

        print("Analysis completed successfully!")
        print(f"All outputs saved to: {self.post_dir}")


def main():
    """Command-line entrypoint for Intervor ABW atomic post-analysis.

    Parses arguments, initializes :class:`IntervolAnalyzer`, and executes the
    analysis workflow.

    Returns
    -------
    int
        Exit code (0 on success, 1 on error).

    Examples
    --------
    python intervor_abw_atomic_plugin_post_analysis.py -d ./output -p ./post -w 80 --viewer ngl
    """
    parser = argparse.ArgumentParser(
        description="Analyze molecular interface data from Intervor ABW atomic output."
    )
    parser.add_argument(
        "-d",
        "--output-dir",
        required=True,
        help="Directory containing the interface XML and log files",
    )
    parser.add_argument(
        "-p",
        "--post-dir",
        required=True,
        help="Directory to store post-analysis outputs",
    )
    parser.add_argument(
        "-w",
        "--wrap-width",
        type=int,
        help="Character width for wrapping interface strings (e.g., 50, 80, 120)",
    )
    parser.add_argument(
        "--viewer",
        choices=["vmd", "pymol", "ngl", "chimerax"],
        help="Viewer type for visualization files (vmd, pymol, ngl, or chimerax supported)",
    )

    args = parser.parse_args()

    if not os.path.exists(args.output_dir):
        print(f"Error: Output directory does not exist: {args.output_dir}")
        return 1

    runner = IntervorPostRunner(Path(args.output_dir), Path(args.post_dir), args.viewer, getattr(args, 'wrap_width', None))
    runner.run()
    return 0


if __name__ == "__main__":
    exit(main())
