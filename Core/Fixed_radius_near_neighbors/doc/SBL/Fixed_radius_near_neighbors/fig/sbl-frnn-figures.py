#!/usr/bin/env python3

"""Draws the figures of the user manual of Fixed_radius_near_neighbors, in 2D:

  frnn-grid.png       the grid: the cells of side delta, a cell and its forward neighbour cells
  frnn-kd-tree.png    the kd-tree and the fuzzy sphere of a query
  frnn-Verlet-list.png the Verlet list: the radius delta + skin at the last build, the moves below skin / 2

  sbl-frnn-figures.py [-o output_directory]

Writes the figures in the directory of the script by default. Requires matplotlib and numpy.
"""

import argparse
import os

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Circle, FancyArrowPatch, Rectangle

INK = "#222222"
MUTED = "#9a9a9a"
BLUE = "#2f6db5"
ORANGE = "#d9822b"
LIGHT_BLUE = "#cfe0f3"
LIGHT_ORANGE = "#f6dcc0"
GREEN = "#3c9a5f"


def setup(ax, xlim, ylim):
    ax.set_xlim(*xlim)
    ax.set_ylim(*ylim)
    ax.set_aspect("equal")
    ax.axis("off")


def random_points(rng, n, xlim, ylim, min_distance):
    """n points in the box, at least min_distance apart (a density bounded as for atoms)."""
    points = []
    while len(points) < n:
        p = np.array([rng.uniform(*xlim), rng.uniform(*ylim)])
        if all(np.linalg.norm(p - q) >= min_distance for q in points):
            points.append(p)
    return np.array(points)


def draw_grid(fname):
    """The grid of cells of side delta: the pairs of a point closer than delta are in its cell or in the 8
    adjacent cells; the cell of the point visits its own pairs and those of its 4 forward neighbours (13 of 26
    in 3D), so that each pair of cells is visited once."""
    rng = np.random.default_rng(3)
    delta, nx, ny = 1.0, 6, 5
    points = random_points(rng, 70, (0.05, nx - 0.05), (0.05, ny - 0.05), 0.33)
    cx, cy = 2, 2  # the cell
    forward = [(1, 0), (-1, 1), (0, 1), (1, 1)]  # (dy, dx) lexicographically positive
    backward = [(-dx, -dy) for dx, dy in forward]

    fig, ax = plt.subplots(figsize=(6.4, 5.6))
    setup(ax, (-0.3, nx + 0.3), (-0.75, ny + 0.3))
    for dx, dy in forward:
        ax.add_patch(Rectangle((cx + dx, cy + dy), 1, 1, facecolor=LIGHT_ORANGE, edgecolor="none"))
    for dx, dy in backward:
        ax.add_patch(Rectangle((cx + dx, cy + dy), 1, 1, facecolor="none", edgecolor=MUTED, linewidth=0, hatch="///"))
    ax.add_patch(Rectangle((cx, cy), 1, 1, facecolor=LIGHT_BLUE, edgecolor="none"))
    for i in range(nx + 1):
        ax.plot([i, i], [0, ny], color=MUTED, linewidth=0.8)
    for j in range(ny + 1):
        ax.plot([0, nx], [j, j], color=MUTED, linewidth=0.8)

    # A point of the cell, its circle of radius delta and its pairs closer than delta
    in_cell = [p for p in points if cx < p[0] < cx + 1 and cy < p[1] < cy + 1]
    p = min(in_cell, key=lambda q: np.linalg.norm(q - (cx + 0.7, cy + 0.65)))
    ax.add_patch(Circle(p, delta, facecolor="none", edgecolor=BLUE, linewidth=1.5))
    for q in points:
        if 0 < np.linalg.norm(q - p) < delta:
            ax.plot([p[0], q[0]], [p[1], q[1]], color=BLUE, linewidth=1.2)
    ax.scatter(points[:, 0], points[:, 1], s=14, color=INK, zorder=3)
    ax.scatter([p[0]], [p[1]], s=40, color=BLUE, zorder=4)
    ax.annotate("", xy=(p[0] + delta, p[1]), xytext=p, arrowprops=dict(arrowstyle="->", color=BLUE, linewidth=1.2))
    ax.text(p[0] + delta / 2, p[1] + 0.07, r"$\delta$", color=BLUE, ha="center", va="bottom", fontsize=13)

    # Side of a cell
    ax.annotate("", xy=(0, -0.25), xytext=(1, -0.25), arrowprops=dict(arrowstyle="<->", color=INK, linewidth=1))
    ax.text(0.5, -0.32, r"$\delta$", ha="center", va="top", fontsize=12)

    handles = [Rectangle((0, 0), 1, 1, facecolor=LIGHT_BLUE),
               Rectangle((0, 0), 1, 1, facecolor=LIGHT_ORANGE),
               Rectangle((0, 0), 1, 1, facecolor="white", hatch="///", edgecolor=MUTED)]
    ax.legend(handles, ["a cell: its own pairs", "its forward neighbours: pairs visited from this cell",
                        "its other neighbours: pairs visited from them"],
              loc="lower right", bbox_to_anchor=(1.0, -0.17), fontsize=8.5, frameon=False)
    fig.savefig(fname, dpi=150, bbox_inches="tight")
    plt.close(fig)


def kd_tree_leaves(points, depth, box, leaf_size, leaves, splits):
    """The leaves (boxes and their points) of a kd-tree splitting at the median, x and y alternately."""
    if len(points) <= leaf_size:
        leaves.append((box, points))
        return
    axis = depth % 2
    points = points[np.argsort(points[:, axis])]
    m = len(points) // 2
    value = (points[m - 1, axis] + points[m, axis]) / 2
    (x0, y0), (x1, y1) = box
    if axis == 0:
        splits.append(((value, y0), (value, y1)))
        kd_tree_leaves(points[:m], depth + 1, ((x0, y0), (value, y1)), leaf_size, leaves, splits)
        kd_tree_leaves(points[m:], depth + 1, ((value, y0), (x1, y1)), leaf_size, leaves, splits)
    else:
        splits.append(((x0, value), (x1, value)))
        kd_tree_leaves(points[:m], depth + 1, ((x0, y0), (x1, value)), leaf_size, leaves, splits)
        kd_tree_leaves(points[m:], depth + 1, ((x0, value), (x1, y1)), leaf_size, leaves, splits)


def box_distances(box, p):
    """The smallest and the largest distances from p to the box."""
    (x0, y0), (x1, y1) = box
    near = np.hypot(max(x0 - p[0], 0, p[0] - x1), max(y0 - p[1], 0, p[1] - y1))
    far = np.hypot(max(abs(p[0] - x0), abs(p[0] - x1)), max(abs(p[1] - y0), abs(p[1] - y1)))
    return near, far


def draw_kd_tree(fname):
    """The kd-tree and the fuzzy sphere of the query of a point: radius delta + epsilon and fuzziness epsilon,
    so that a node within delta + 2 epsilon is reported as a whole, a node beyond delta is skipped, and the
    candidates are filtered with the exact distance."""
    rng = np.random.default_rng(7)
    width, height = 6.0, 5.0
    points = random_points(rng, 60, (0.05, width - 0.05), (0.05, height - 0.05), 0.3)
    leaves, splits = [], []
    kd_tree_leaves(points, 0, ((0, 0), (width, height)), 3, leaves, splits)
    delta, epsilon = 1.3, 0.25
    p = min(points, key=lambda q: np.linalg.norm(q - (3.0, 2.5)))

    fig, ax = plt.subplots(figsize=(6.4, 5.6))
    setup(ax, (-0.3, width + 0.3), (-0.75, height + 0.3))
    for box, _ in leaves:
        near, far = box_distances(box, p)
        if far <= delta + 2 * epsilon:
            color = LIGHT_BLUE  # reported as a whole
        elif near < delta:
            color = LIGHT_ORANGE  # visited: its points are tested
        else:
            continue  # skipped
        (x0, y0), (x1, y1) = box
        ax.add_patch(Rectangle((x0, y0), x1 - x0, y1 - y0, facecolor=color, edgecolor="none"))
    ax.add_patch(Rectangle((0, 0), width, height, facecolor="none", edgecolor=MUTED, linewidth=0.8))
    for (a, b) in splits:
        ax.plot([a[0], b[0]], [a[1], b[1]], color=MUTED, linewidth=0.8)

    ax.add_patch(Circle(p, delta, facecolor="none", edgecolor=BLUE, linewidth=1.5))
    ax.add_patch(Circle(p, delta + 2 * epsilon, facecolor="none", edgecolor=BLUE, linewidth=1.2, linestyle="--"))
    for q in points:
        if 0 < np.linalg.norm(q - p) < delta:
            ax.plot([p[0], q[0]], [p[1], q[1]], color=BLUE, linewidth=1.2)
    ax.scatter(points[:, 0], points[:, 1], s=14, color=INK, zorder=3)
    ax.scatter([p[0]], [p[1]], s=40, color=BLUE, zorder=4)
    ax.annotate("", xy=(p[0] - delta, p[1]), xytext=p, arrowprops=dict(arrowstyle="->", color=BLUE, linewidth=1.2))
    ax.text(p[0] - delta / 2, p[1] + 0.07, r"$\delta$", color=BLUE, ha="center", va="bottom", fontsize=13)
    angle = np.radians(-50)
    tip = p + (delta + 2 * epsilon) * np.array([np.cos(angle), np.sin(angle)])
    ax.annotate(r"$\delta + 2\varepsilon$", xy=tip, xytext=tip + (0.45, -0.35), color=BLUE, fontsize=11,
                arrowprops=dict(arrowstyle="-", color=BLUE, linewidth=0.8))

    handles = [Rectangle((0, 0), 1, 1, facecolor=LIGHT_BLUE),
               Rectangle((0, 0), 1, 1, facecolor=LIGHT_ORANGE),
               Rectangle((0, 0), 1, 1, facecolor="white", edgecolor=MUTED)]
    ax.legend(handles, [r"node within $\delta + 2\varepsilon$: reported as a whole",
                        r"node meeting the disk of radius $\delta$: its points are tested",
                        r"node beyond $\delta$: skipped"],
              loc="lower right", bbox_to_anchor=(1.0, -0.17), fontsize=8.5, frameon=False)
    fig.savefig(fname, dpi=150, bbox_inches="tight")
    plt.close(fig)


def draw_Verlet_list(fname):
    """The Verlet list of a point: the points closer than delta + s at the last build (the reference
    positions). While no point has moved by more than s / 2, a point closer than delta now was closer than
    delta + s then: the list holds the pairs closer than delta."""
    rng = np.random.default_rng(11)
    width, height = 6.0, 5.0
    delta, skin = 1.2, 0.8
    reference = random_points(rng, 45, (0.05, width - 0.05), (0.05, height - 0.05), 0.33)
    p_index = int(np.argmin(np.linalg.norm(reference - (3.0, 2.5), axis=1)))
    # Moves below s / 2
    angles = rng.uniform(0, 2 * np.pi, len(reference))
    lengths = rng.uniform(0.1, 0.95, len(reference)) * skin / 2
    current = reference + np.column_stack([np.cos(angles), np.sin(angles)]) * lengths[:, None]
    p_ref, p = reference[p_index], current[p_index]
    in_list = [i for i in range(len(reference)) if i != p_index and np.linalg.norm(reference[i] - p_ref) < delta + skin]

    fig, ax = plt.subplots(figsize=(6.4, 5.6))
    setup(ax, (-0.3, width + 0.3), (-0.75, height + 0.3))
    ax.add_patch(Circle(p_ref, delta + skin, facecolor=LIGHT_ORANGE, edgecolor=ORANGE, linewidth=1.2, linestyle="--"))
    ax.add_patch(Circle(p, delta, facecolor=LIGHT_BLUE, edgecolor=BLUE, linewidth=1.5, alpha=0.9))

    for i in range(len(reference)):
        ax.add_patch(FancyArrowPatch(reference[i], current[i], arrowstyle="-|>", mutation_scale=7, color=MUTED, linewidth=0.8))
    ax.scatter(reference[:, 0], reference[:, 1], s=14, facecolor="white", edgecolor=MUTED, zorder=3)
    ax.scatter(current[:, 0], current[:, 1], s=14, color=INK, zorder=4)
    ax.scatter(current[in_list, 0], current[in_list, 1], s=22, color=ORANGE, zorder=4)
    close = [i for i in in_list if np.linalg.norm(current[i] - p) < delta]
    for i in close:
        ax.plot([p[0], current[i][0]], [p[1], current[i][1]], color=BLUE, linewidth=1.2, zorder=4)
    ax.scatter(current[close, 0], current[close, 1], s=22, color=BLUE, zorder=5)
    ax.scatter([p[0]], [p[1]], s=40, color=BLUE, zorder=6)

    ax.annotate("", xy=(p[0] - delta, p[1]), xytext=p, arrowprops=dict(arrowstyle="->", color=BLUE, linewidth=1.2))
    ax.text(p[0] - delta / 2, p[1] - 0.07, r"$\delta$", color=BLUE, ha="center", va="top", fontsize=13)
    angle = np.radians(-45)
    tip = p_ref + (delta + skin) * np.array([np.cos(angle), np.sin(angle)])
    ax.annotate(r"$\delta + s$ (last build)", xy=tip, xytext=tip + (0.3, -0.45), color=ORANGE, fontsize=11,
                arrowprops=dict(arrowstyle="-", color=ORANGE, linewidth=0.8))

    handles = [plt.Line2D([], [], marker="o", linestyle="", markerfacecolor="white", markeredgecolor=MUTED),
               plt.Line2D([], [], marker="o", linestyle="", color=INK),
               plt.Line2D([], [], marker="o", linestyle="", color=ORANGE),
               plt.Line2D([], [], marker="o", linestyle="", color=BLUE)]
    ax.legend(handles, [r"position at the last build (moves below $s/2$)", "current position",
                        r"in the list: closer than $\delta + s$ at the last build", r"reported: closer than $\delta$ now"],
              loc="lower right", bbox_to_anchor=(1.0, -0.2), fontsize=8.5, frameon=False)
    fig.savefig(fname, dpi=150, bbox_inches="tight")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("-o", "--output-dir", default=os.path.dirname(os.path.abspath(__file__)),
                        help="Directory of the figures (default: that of the script)")
    args = parser.parse_args()
    for name, draw in (("frnn-grid.png", draw_grid), ("frnn-kd-tree.png", draw_kd_tree),
                       ("frnn-Verlet-list.png", draw_Verlet_list)):
        fname = os.path.join(args.output_dir, name)
        draw(fname)
        print("written", fname)


if __name__ == "__main__":
    main()
