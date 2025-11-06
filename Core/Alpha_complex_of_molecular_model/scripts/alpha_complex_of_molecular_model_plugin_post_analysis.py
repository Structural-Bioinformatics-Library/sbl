#!/usr/bin/env python3
from __future__ import annotations
from pathlib import Path
from typing import Optional, List
import argparse

from alpha_complex_of_molecular_model_post_analysis_services import (
    THREEJSBuilder,
    SummaryWriter,
)


class AlphaComplexPostRunner:
    """Post-analysis runner for Alpha Complex of Molecular Model plugin.

    Responsibilities:
    - extract the relevant data from output files and prepare input json for threejs viewer
    """

    def __init__(self, output_dir: Path, post_dir: Path, viewer: Optional[str] = None, type: Optional[List[int]] = None):
        self.output_dir = output_dir
        self.post_dir = post_dir
        self.viewer = viewer
        self.type = type

        self.output_text1_path = post_dir / "outputText1.txt"

    def run(self) -> None:
        # Ensure post dir exists
        self.post_dir.mkdir(parents=True, exist_ok=True)
        threejs = THREEJSBuilder(self.output_dir, self.post_dir, self.type)
        summary = SummaryWriter()
        
        if self.viewer:
            if self.viewer.lower() == "threejs" or self.viewer.lower() == "web":
                threejs.create()
            else:
                print(f"Viewer type '{self.viewer}' not supported for Alpha Complex plugin.")
        summary.write(self.output_dir, self.post_dir, self.type)
        
        print("Alpha Complex post-analysis completed.")
        print(f"Post-analysis outputs are in: {self.post_dir}")
        

def main():
    parser = argparse.ArgumentParser(description="Analyze Alpha Complex of Molecular Model data from SBL exe output.")
    parser.add_argument("-d", "--output-dir", required=True, help="Directory containing the output files")
    parser.add_argument("-p", "--post-dir", required=True, help="Directory to store post-analysis outputs")
    parser.add_argument("--viewer", choices=["threejs", "web"], default="threejs", help="Viewer type for visualization files (threejs)")
    parser.add_argument(
        "-t", "--type",
        nargs="+",
        type=int,
        choices=[0, 1, 2],
        default=[0, 1],
        help="Select one or more types to display: 0=SINGULAR 1=REGULAR 2=INTERIOR (e.g., -t 0 2)"
    )

    args = parser.parse_args()

    runner = AlphaComplexPostRunner(
        output_dir=Path(args.output_dir),
        post_dir=Path(args.post_dir),
        viewer=args.viewer,
        type=args.type
    )
    runner.run()
    return 0

if __name__ == "__main__":
    exit(main())