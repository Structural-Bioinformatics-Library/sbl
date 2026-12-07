#!/usr/bin/env python3

"""
sbl-mds.py — plot outputs of the sbl-mds C++ driver.

Reads the CSVs produced by `sbl-mds.exe` from an input directory and
produces a scree plot plus the 2D and (when available) 3D embeddings.

Inputs (in --in-dir):
    eigenvalues.csv       signed centered-Gram eigenvalues (optional for legacy outputs)
    singular_values.csv   one value per line, descending order (with header)
    embedding_2d.csv      label,x1,x2[,is_landmark]
    embedding_3d.csv      label,x1,x2,x3[,is_landmark]   (optional)
    labels.csv            label[,is_landmark]            (sanity-check / fallback)

Outputs (in --out-dir):
    scree.<fmt>
    embedding_2d.<fmt>
    embedding_2d_heatmap.<fmt>
    embedding_3d.<fmt>   (when 3D embedding is present)
    scree_plot_data.csv
    embedding_2d_plot_data.csv
    embedding_2d_heatmap_data.npz
    embedding_3d_plot_data.csv   (when 3D embedding is present)
    mds_plot_metadata.json

Usage examples:
    sbl-mds.py --in-dir mds_out
    sbl-mds.py --in-dir mds_out --out-dir figs --format png
    sbl-mds.py --in-dir mds_out --no-labels --figsize 6x6
    sbl-mds.py --in-dir mds_out --xlim -5,5 --ylim -4,4
    sbl-mds.py --in-dir mds_out --reference-labels EXP0 EXP1
"""

import os
import sys
import argparse
from pathlib import Path

from SBL.Params_base import SBL_base_parser
from SBL.MDS_plots import MDSPlotStyle, MDSResult, MDSPlotter


def _parse_figsize(s):
    """Parse a 'WxH' string into a (float, float) tuple."""
    if s is None:
        return None
    try:
        w, h = s.lower().split('x')
        return (float(w), float(h))
    except Exception:
        raise argparse.ArgumentTypeError(
            f"--figsize must be 'WxH' (e.g. 6x5), got '{s}'"
        )


class Project:
    def __init__(self, options):
        self.m_options = options

    def run(self):
        opts = self.m_options
        verbose = opts.m_verbose_level

        in_dir = opts.m_in_dir
        out_dir = opts.m_out_dir or in_dir
        if not os.path.isdir(in_dir):
            print(f"Error: input directory '{in_dir}' not found.",
                  file=sys.stderr)
            sys.exit(1)
        os.makedirs(out_dir, exist_ok=True)

        if verbose >= 1:
            print(f"[sbl-mds.py] loading MDS results from {in_dir}")
        try:
            result = MDSResult.from_directory(in_dir)
        except FileNotFoundError as e:
            print(f"Error: {e}", file=sys.stderr)
            sys.exit(1)

        if verbose >= 2:
            n = len(result.labels_2d)
            n_lm = (int(result.is_landmark_2d.sum())
                    if result.is_landmark_2d is not None else 0)
            print(f"[sbl-mds.py] {n} points ({n_lm} landmark{'s' if n_lm != 1 else ''}); "
                  f"3D embedding {'present' if result.has_3d else 'absent'}")

        style = MDSPlotStyle(
            figsize=_parse_figsize(opts.m_figsize),
            dpi=opts.m_dpi,
            font_size=opts.m_font_size,
            sample_marker_size=opts.m_sample_marker_size,
            landmark_marker_size=opts.m_landmark_marker_size,
            xlim=opts.m_xlim,
            ylim=opts.m_ylim,
        )
        plotter = MDSPlotter(result, style,
                             reference_labels=opts.m_reference_labels)
        plotter.plot_all(out_dir, fmt=opts.m_format,
                         show_labels=opts.m_show_labels)

        if verbose >= 1:
            print(f"[sbl-mds.py] wrote figures to {out_dir}")


def main():
    discarded = {"--ifpath", "--idpath", "--odpath", "--repeats",
                 "--inclfig", "--no-par"}
    base_parser = SBL_base_parser.get_base_parser(discarded)
    parser = argparse.ArgumentParser(
        description="Plot outputs of the sbl-mds C++ driver",
        parents=[base_parser],
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )

    parser.add_argument("--in-dir", dest="m_in_dir", required=True,
                        help="Directory holding sbl-mds output CSVs")
    parser.add_argument("--out-dir", dest="m_out_dir", default=None,
                        help="Where to write figures (default: same as --in-dir)")
    parser.add_argument("--format", dest="m_format", default="pdf",
                        choices=("pdf", "png", "svg"),
                        help="Output figure format")
    parser.add_argument("--figsize", dest="m_figsize", default=None,
                        help="Figure size as 'WxH' in inches (e.g. 6x5)")
    parser.add_argument("--xlim", dest="m_xlim", default=None,
                        help="2D x-axis limits as 'min,max' or 'min:max'")
    parser.add_argument("--ylim", dest="m_ylim", default=None,
                        help="2D y-axis limits as 'min,max' or 'min:max'")
    parser.add_argument("--labels", dest="m_show_labels", action="store_true",
                        help="Annotate landmark points with their labels")
    parser.add_argument("--reference-labels", nargs="*",
                        dest="m_reference_labels", default=None,
                        help="Labels to render as experiment points")

    parser.add_argument("--dpi", dest="m_dpi", type=int, default=300,
                        help="DPI for saved figures")
    parser.add_argument("--font-size", dest="m_font_size", type=float,
                        default=10.0, help="Base font size")
    parser.add_argument("--sample-marker-size", dest="m_sample_marker_size",
                        type=float, default=18.0,
                        help="Scatter marker size for sample points")
    parser.add_argument("--landmark-marker-size", dest="m_landmark_marker_size",
                        type=float, default=70.0,
                        help="Scatter marker size for seeding/landmark points")

    options = parser.parse_args()
    proj = Project(options)
    proj.run()


if __name__ == "__main__":
    main()
