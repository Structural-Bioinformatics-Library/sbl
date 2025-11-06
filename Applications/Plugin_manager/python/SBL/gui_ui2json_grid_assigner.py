from typing import Dict, List

class _GridAssigner:
    @staticmethod
    def assign_columns_and_rows(
        widgets: List[Dict],
        resolve_overlaps: bool = True,
    ) -> None:
        """Assign grid coordinates to widgets using a fixed 5 px grid.

        Algorithm:
            - Compute min_x/min_y to normalize coordinates.
            - Use fixed unit size = 5 px in both directions.
            - Each 5 px slab is one column or row (1-based, inclusive spans).
            - col_start = floor((x - min_x)/5) + 1
                col_end   = floor((x + width - 1 - min_x)/5) + 1
                (same for rows)
            - Optional simple overlap resolution (row-major relocation) retained.

        Inputs:
            - widgets: list of widget dicts containing x/y/width/height (px).
            - resolve_overlaps: if True, attempt naive row-major deconfliction.

        Side effects:
            - Mutates each widget dict in-place to add col_start/col_end and
                row_start/row_end keys.

        Notes:
            - The grid is derived from the bounding box of all widgets, so the
                maximum col/row indices depend on their extents.
        """
        if not widgets:
            return

        import math

        UNIT = 5  # fixed cell size (px)

        # Determine envelope
        min_x = math.inf; min_y = math.inf
        max_x = -math.inf; max_y = -math.inf
        for w in widgets:
            x = float(w["x"]); y = float(w["y"])
            w_ = float(w.get("width", 0)); h_ = float(w.get("height", 0))
            min_x = min(min_x, x); min_y = min(min_y, y)
            max_x = max(max_x, x + w_); max_y = max(max_y, y + h_)
        if max_x <= min_x: max_x = min_x + 1
        if max_y <= min_y: max_y = min_y + 1

        grid_cols = max(1, int(math.ceil((max_x - min_x) / UNIT)))
        grid_rows = max(1, int(math.ceil((max_y - min_y) / UNIT)))

        # Initial mapping to fixed units
        for w in widgets:
            x = float(w["x"]); y = float(w["y"])
            w_ = max(1.0, float(w.get("width", 0)))
            h_ = max(1.0, float(w.get("height", 0)))

            left_rel = x - min_x
            right_rel = (x + w_ - 1) - min_x  # -1 so exact multiple stays inside
            top_rel = y - min_y
            bottom_rel = (y + h_ - 1) - min_y

            col_start = int(left_rel // UNIT) + 1
            col_end   = int(right_rel // UNIT) + 1
            row_start = int(top_rel // UNIT) + 1
            row_end   = int(bottom_rel // UNIT) + 1

            col_start = max(1, min(grid_cols, col_start))
            col_end   = max(1, min(grid_cols, col_end))
            row_start = max(1, min(grid_rows, row_start))
            row_end   = max(1, min(grid_rows, row_end))

            if col_end < col_start: col_end = col_start
            if row_end < row_start: row_end = row_start

            w["col_start"] = col_start
            w["col_end"] = col_end
            w["row_start"] = row_start
            w["row_end"] = row_end

        if not resolve_overlaps:
            return

        # Overlap resolution (simple row-major relocation)
        def alloc_grid(r, c):
            return [[None for _ in range(c)] for _ in range(r)]
        occ = alloc_grid(grid_rows, grid_cols)

        def fits(r0, r1, c0, c1):
            if r1 > len(occ) or c1 > len(occ[0]): return False
            for rr in range(r0-1, r1):
                for cc in range(c0-1, c1):
                    if occ[rr][cc] is not None:
                        return False
            return True

        def mark(wd, tag):
            for rr in range(wd["row_start"]-1, wd["row_end"]):
                for cc in range(wd["col_start"]-1, wd["col_end"]):
                    occ[rr][cc] = tag

        def extend_rows(extra_needed):
            nonlocal grid_rows, occ
            while len(occ) < extra_needed:
                occ.append([None]*grid_cols)
            grid_rows = len(occ)

        ordered = list(enumerate(widgets))  # preserve original order

        for idx, w in ordered:
            overlap = False
            for rr in range(w["row_start"]-1, w["row_end"]):
                for cc in range(w["col_start"]-1, w["col_end"]):
                    if occ[rr][cc] is not None:
                        overlap = True
                        break
                if overlap: break

            if not overlap:
                mark(w, idx)
                continue

            span_rows = w["row_end"] - w["row_start"] + 1
            span_cols = w["col_end"] - w["col_start"] + 1

            placed = False
            for r_start in range(1, grid_rows - span_rows + 2):
                for c_start in range(1, grid_cols - span_cols + 2):
                    r_end = r_start + span_rows - 1
                    c_end = c_start + span_cols - 1
                    if fits(r_start, r_end, c_start, c_end):
                        w["row_start"], w["row_end"] = r_start, r_end
                        w["col_start"], w["col_end"] = c_start, c_end
                        mark(w, idx)
                        placed = True
                        break
                if placed: break

            if placed:
                continue

            # Need extra rows
            extend_rows(grid_rows + span_rows)
            r_start = grid_rows - span_rows + 1
            r_end = grid_rows
            c_start = 1
            if span_cols > grid_cols:
                span_cols = grid_cols
            c_end = c_start + span_cols - 1
            w["row_start"], w["row_end"] = r_start, r_end
            w["col_start"], w["col_end"] = c_start, c_end
            mark(w, idx)