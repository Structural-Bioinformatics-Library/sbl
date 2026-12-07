#!/usr/bin/env python3

"""Draws the figures of the benchmark of the finders, from the CSV file written by
example_fixed_radius_near_neighbors_benchmark.exe:

  frnn-benchmark-static.png   the time of one query versus the number of points, for each finder
  frnn-benchmark-dynamic.png  the speed-up of the Verlet list over the grid along a random walk,
                              versus the maximum length of the steps, for each skin

  sbl-frnn-benchmark-plot.py benchmark.csv [-o output_directory]

Writes the figures in the directory of the script by default. Requires matplotlib.
"""

import argparse
import csv
import os
from collections import defaultdict

import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator

INK = "#222222"
MUTED = "#9a9a9a"
GRID = "#e4e4e4"
# Categorical colors, in a fixed order (checked for color vision deficiencies); the series are also
# told apart by their markers and named at the end of their line
COLORS = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4"]
MARKERS = ["o", "s", "^", "D", "v"]


def read_rows(file_name):
    with open(file_name) as f:
        rows = list(csv.DictReader(f))
    for row in rows:
        for key in ("n", "steps", "pairs", "builds"):
            row[key] = int(row[key])
        for key in ("delta", "parameter", "amplitude", "time"):
            row[key] = float(row[key])
    return rows


def style(ax):
    ax.grid(True, color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(MUTED)
    ax.tick_params(colors=INK, labelsize=9)


def plain_ticks(axis, values):
    """Ticks at the given values of a log axis, written as plain numbers."""
    axis.set_major_locator(FixedLocator(values))
    axis.set_minor_locator(NullLocator())
    axis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))


def label_ends(ax, ends, ratio):
    """Names the series at the end of their lines, in the ink color: ends is a list of (x, y, text), the
    labels being moved apart vertically so that two of them are at least a factor ratio apart (log axis)."""
    ends = sorted(ends, key=lambda e: e[1])
    positions = []
    for x, y, text in ends:
        positions.append(max(y, positions[-1] * ratio) if positions else y)
    for (x, y, text), position in zip(ends, positions):
        ax.annotate(text, (x, y), xytext=(x * 1.15, position), textcoords="data", va="center", fontsize=8.5, color=INK)


def static_figure(rows, output):
    # The series: (label, method, parameter); the Verlet list at its first query, skin 1
    series = [("grid", "grid", 0.0), ("brute force", "brute_force", 0.0), ("kd-tree, eps = 1", "kd_tree", 1.0),
              ("kd-tree, eps = 3", "kd_tree", 3.0), ("Verlet list, 1st query, s = 1", "Verlet_list", 1.0)]
    static = [r for r in rows if r["scenario"] == "static"]
    deltas = sorted({r["delta"] for r in static})
    fig, axes = plt.subplots(1, len(deltas), figsize=(5.2 * len(deltas), 4.2), sharey=True)
    axes = axes if len(deltas) > 1 else [axes]
    for ax, delta in zip(axes, deltas):
        style(ax)
        ends = []
        for k, (label, method, parameter) in enumerate(series):
            points = sorted((r["n"], r["time"]) for r in static
                            if r["delta"] == delta and r["method"] == method and r["parameter"] == parameter and r["system"] == "random")
            if not points:
                continue
            xs, ys = zip(*points)
            ax.plot(xs, ys, color=COLORS[k], marker=MARKERS[k], markersize=6, linewidth=2, label=label)
            ends.append((xs[-1], ys[-1], label))
            # The protein: a hollow marker of the same series
            for r in static:
                if r["delta"] == delta and r["method"] == method and r["parameter"] == parameter and r["system"] != "random":
                    ax.plot(r["n"], r["time"], linestyle="none", marker=MARKERS[k], markersize=9, markerfacecolor="white",
                            markeredgecolor=COLORS[k], markeredgewidth=1.8)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ns = sorted({r["n"] for r in static})
        ax.set_xlim(ns[0] / 1.5, ns[-1] * 14)  # room for the names of the series
        plain_ticks(ax.xaxis, ns)
        times = [r["time"] for r in static]
        ax.set_ylim(min(times) / 1.6, max(times) * 4)  # room for the names of the series above the lines
        label_ends(ax, ends, 1.7)
        plain_ticks(ax.yaxis, [v for v in (1e-4, 1e-3, 1e-2, 0.1, 1, 10, 100) if min(times) / 10 <= v <= max(times) * 10])
        ax.set_title(f"delta = {delta:g} angstroms", fontsize=10, color=INK)
        ax.set_xlabel("number of points", fontsize=9, color=INK)
    axes[0].set_ylabel("time of one query (s)", fontsize=9, color=INK)
    handles, labels = axes[0].get_legend_handles_labels()
    handles.append(plt.Line2D([], [], linestyle="none", marker="o", markersize=9, markerfacecolor="white", markeredgecolor=MUTED))
    labels.append("hollow: atoms of the PDB file")
    fig.legend(handles, labels, loc="lower center", ncol=3, frameon=False, fontsize=8.5)
    fig.tight_layout(rect=(0, 0.12, 1, 1))
    fig.savefig(os.path.join(output, "frnn-benchmark-static.png"), dpi=150)
    plt.close(fig)


def dynamic_figure(rows, output):
    dynamic = [r for r in rows if r["scenario"] == "dynamic"]
    systems = sorted({r["system"] for r in dynamic}, key=lambda s: (s != "random", s))
    deltas = sorted({r["delta"] for r in dynamic})
    skins = sorted({r["parameter"] for r in dynamic if r["method"] == "Verlet_list"})
    grid_time = {(r["system"], r["delta"], r["amplitude"]): r["time"] for r in dynamic if r["method"] == "grid"}
    # One row per delta, one column per system
    fig, axes = plt.subplots(len(deltas), len(systems), figsize=(5.2 * len(systems), 3.8 * len(deltas)), sharex=True, sharey=True,
                             squeeze=False)
    for j, system in enumerate(systems):
        for i, delta in enumerate(deltas):
            ax = axes[i][j]
            style(ax)
            ax.axhline(1.0, color=MUTED, linewidth=1, linestyle="--")
            ends = []
            for k, skin in enumerate(skins):
                points = sorted((r["amplitude"], grid_time[(system, delta, r["amplitude"])] / r["time"], r["builds"]) for r in dynamic
                                if r["system"] == system and r["delta"] == delta and r["method"] == "Verlet_list" and r["parameter"] == skin)
                xs, ys, builds = zip(*points)
                ax.plot(xs, ys, color=COLORS[k], marker=MARKERS[k], markersize=6, linewidth=2, label=f"skin s = {skin:g}")
                ends.append((xs[-1], ys[-1], f"s = {skin:g}"))
            ax.set_xscale("log")
            ax.set_yscale("log")
            label_ends(ax, ends, 1.22)
            n = next(r["n"] for r in dynamic if r["system"] == system)
            name = "random points" if system == "random" else system
            ax.set_title(f"{name} (n = {n}), delta = {delta:g}", fontsize=10, color=INK)
            if i == len(deltas) - 1:
                ax.set_xlabel("maximum displacement of a point per step (angstroms)", fontsize=9, color=INK)
            if j == 0:
                ax.set_ylabel("speed-up over the grid", fontsize=9, color=INK)
    amplitudes = sorted({r["amplitude"] for r in dynamic})
    speed_ups = [grid_time[(r["system"], r["delta"], r["amplitude"])] / r["time"] for r in dynamic if r["method"] == "Verlet_list"]
    for ax in axes.flat:
        ax.set_xlim(amplitudes[0] / 1.4, amplitudes[-1] * 2.2)
        plain_ticks(ax.xaxis, amplitudes)
        plain_ticks(ax.yaxis, [v for v in (0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 50, 100) if min(speed_ups) / 2 <= v <= max(speed_ups) * 2])
    handles, labels = axes[0][0].get_legend_handles_labels()
    handles.append(plt.Line2D([], [], color=MUTED, linestyle="--"))
    labels.append("grid (speed-up 1)")
    fig.legend(handles, labels, loc="lower center", ncol=len(labels), frameon=False, fontsize=8.5)
    fig.tight_layout(rect=(0, 0.06 if len(deltas) > 1 else 0.1, 1, 1))
    fig.savefig(os.path.join(output, "frnn-benchmark-dynamic.png"), dpi=150)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("csv", help="the CSV file written by example_fixed_radius_near_neighbors_benchmark.exe")
    parser.add_argument("-o", "--output", default=os.path.dirname(os.path.abspath(__file__)), help="output directory")
    args = parser.parse_args()
    rows = read_rows(args.csv)
    static_figure(rows, args.output)
    dynamic_figure(rows, args.output)


if __name__ == "__main__":
    main()
