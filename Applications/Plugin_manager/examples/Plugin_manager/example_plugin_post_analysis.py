# [all]
#!/usr/bin/env python3
"""Runner for Spectraldom post-analysis.

This script only parses CLI arguments and delegates all logic to the
SpectraldomPostAnalyzer service.
"""

import argparse
import sys
from pathlib import Path

from spectraldom_post_analysis_services import SpectraldomPostAnalyzer


def parse_args() -> argparse.Namespace:
    """Parse command-line arguments for spectraldom post-analysis."""
    parser = argparse.ArgumentParser(
        description="Process spectraldom outputs: extract quality plot, local maxima, and prepare viewer assets."
    )
    parser.add_argument(
        "-d", "--output-dir", required=True, help="Directory containing run outputs"
    )
    parser.add_argument(
        "-p", "--post-dir", required=True, help="Directory to store post-analysis outputs"
    )
    parser.add_argument(
        "-k", "--k-value", type=int, help="Desired k-value (overrides automatic selection from local maxima)"
    )
    parser.add_argument(
        "--viewer", choices=["vmd", "pymol", "ngl"], help="Viewer type to prepare assets for"
    )
    return parser.parse_args()


def main() -> int:
    """CLI entrypoint for spectraldom post-analysis."""
    args = parse_args()
    out_dir = Path(args.output_dir).resolve()
    post_dir = Path(args.post_dir).resolve()

    if not out_dir.exists():
        print(f"Error: Output directory does not exist: {out_dir}", file=sys.stderr)
        return 1

    analyzer = SpectraldomPostAnalyzer(out_dir, post_dir, k_value=getattr(args, "k_value", None), viewer=getattr(args, "viewer", None))
    rc = analyzer.run()
    if rc == 0:
        print(f"Post-analysis complete. Files saved to: {post_dir}")
    else:
        print(
            f"Post-analysis finished with issues. Check output for details.",
            file=sys.stderr,
        )
    return rc


if __name__ == "__main__":
    sys.exit(main())
# [all]