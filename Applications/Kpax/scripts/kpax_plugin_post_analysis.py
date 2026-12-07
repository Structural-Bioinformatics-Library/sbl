#!/usr/bin/env python3
"""Thin runner for KPAX post-analysis.

This script only parses CLI arguments and delegates all logic to the
KpaxPostAnalyzer service, mirroring the BIF plugin architecture.
"""

import argparse
import sys
from pathlib import Path

from kpax_post_analysis_services import KpaxPostAnalyzer


def parse_args() -> argparse.Namespace:
    """Parse command-line arguments for KPAX post-analysis."""
    parser = argparse.ArgumentParser(
        description="Process KPAX outputs: extract log sections, copy alignment file, and generate an alignment PDF."
    )
    parser.add_argument(
        "-d", "--output-dir", required=True, help="Directory containing KPAX run outputs"
    )
    parser.add_argument(
        "-p",
        "--post-dir",
        required=True,
        help="Directory to store post-analysis outputs (TXT + PDF)",
    )
    parser.add_argument(
        "-g",
        "--gap",
        type=int,
        default=5,
        help="Gap threshold for KPAX alignment graph (default: 5)",
    )
    parser.add_argument(
        "--viewer",
        choices=["vmd", "pymol", "ngl", "chimerax"],
        help="Viewer type for visualization files (vmd, pymol, ngl, or chimerax)",
    )
    return parser.parse_args()


def main() -> int:
    """Main entry point for KPAX post-analysis."""
    args = parse_args()
    out_dir = Path(args.output_dir).resolve()
    post_dir = Path(args.post_dir).resolve()

    if not out_dir.exists():
        print(f"Error: Output directory does not exist: {out_dir}", file=sys.stderr)
        return 1

    analyzer = KpaxPostAnalyzer(out_dir, post_dir, gap=args.gap, viewer=getattr(args, "viewer", None))
    rc = analyzer.run()
    if rc == 0:
        print(f"KPAX post-analysis complete. Files saved to: {post_dir}")
    else:
        print(
            f"KPAX post-analysis finished with issues. Check {post_dir} for details.",
            file=sys.stderr,
        )
    return rc


if __name__ == "__main__":
    sys.exit(main())