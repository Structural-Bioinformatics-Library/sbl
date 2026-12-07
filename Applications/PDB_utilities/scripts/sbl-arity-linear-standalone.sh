#!/usr/bin/env bash
# Usage: ./ca_neighbors.sh input.pdb

# 1. Extract C-alpha atoms only and keep x,y,z coords
awk '$1=="ATOM" && $3=="CA" {print substr($0,31,8), substr($0,39,8), substr($0,47,8)}' "$1" > coords.txt

# 2. Run Python for integer rounding + neighbor counting
python3 - <<'EOF'
import numpy as np
from collections import defaultdict

coords = np.loadtxt("coords.txt")
points = np.rint(coords).astype(int)

R = 12
cell_size = R

# Step 1. Bin points into cubic cells
bins = defaultdict(list)
cell_indices = np.floor_divide(points, cell_size)
for idx, key in enumerate(map(tuple, cell_indices)):
    bins[key].append(idx)

# Step 2. Convert bins to arrays for vectorization
for key in bins:
    bins[key] = np.array(bins[key], dtype=np.int32)

# Precompute neighbor cell offsets (3x3x3 block)
offsets = np.array([[dx, dy, dz] for dx in [-1,0,1]
                                  for dy in [-1,0,1]
                                  for dz in [-1,0,1]])

def count_all_neighbors(points, bins, cell_size, R):
    n = len(points)
    neighbor_counts = np.zeros(n, dtype=np.int32)
    R2 = R * R

    # Process bin by bin
    for cell, idxs in bins.items():
        # coords of points in this bin
        pts = points[idxs]

        # collect candidate neighbors from 27 surrounding bins
        candidates = []
        for off in offsets:
            neigh_cell = tuple(np.add(cell, off))
            if neigh_cell in bins:
                candidates.append(bins[neigh_cell])
        if not candidates:
            continue
        candidates = np.concatenate(candidates)
        cand_pts = points[candidates]

        # Compute all distances in bulk
        diff = pts[:, None, :] - cand_pts[None, :, :]
        d2 = np.einsum("ijk,ijk->ij", diff, diff)  # squared distances
        mask = (d2 <= R2) & (d2 > 0)
        counts = mask.sum(axis=1)

        neighbor_counts[idxs] = counts

    return neighbor_counts

neighbor_counts = count_all_neighbors(points, bins, cell_size, R)

print("Q1, Q3:", np.percentile(neighbor_counts, [25, 75]))
EOF
