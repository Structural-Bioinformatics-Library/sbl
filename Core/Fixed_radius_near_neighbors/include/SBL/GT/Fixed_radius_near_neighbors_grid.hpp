// Copyright (c) 2008-2026 Inria Sophia Antipolis - Méditerranée (France).
// All rights reserved.
//
// This file is part of the STRUCTURAL BIOINFORMATICS LIBRARY (SBL, see http://sbl.inria.fr).
// Inria freely grants, for the duration of the copyright, the worldwide non-exclusive right
// to use this file for non-commercial research purposes only.
// This file remains at your institution and is not published, distributed,
// or otherwise transferred or made available to other than institution employees
// and students involved in research under your supervision.
//
// NO COMMERCIAL USE, EXPLOITATION NOR DISTRIBUTION IS AUTHORIZED BY THIS LICENSE.
// PLEASE CONTACT Inria IF SUCH USE IS DESIRED (sbl-contact@inria.fr).
//
// This file is provided "as is" and user undertakes to use the file on its own and entire liability.
// Any express or implied warranties, including, but not limited to, the implied warranties of merchantability
// and fitness for a particular purpose are disclaimed.
//
// You should have received a copy of the license along with SBL (see LICENSE.txt).
// If not, see <http://sbl.inria.fr/license>
//
// Author(s)     : Sikao Guo
//                 Frederic Cazals
// Contact       : sbl-contact@inria.fr
//
//
#ifndef _SBL_GT_FIXED_RADIUS_NEAR_NEIGHBORS_GRID_HPP_
#define _SBL_GT_FIXED_RADIUS_NEAR_NEIGHBORS_GRID_HPP_

/**
   \file Fixed_radius_near_neighbors_grid.hpp
   \brief Fixed-radius near neighbors with a uniform grid of cubic cells (cell list), dense or hashed.
   \author S. Guo and F. Cazals
   \details
   <b>Namespace</b>: SBL::GT\n
*/

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <unordered_map>
#include <utility>
#include <vector>

namespace SBL::GT {

    /**
       \sbl_add_package_main_class{Fixed_radius_near_neighbors, T_Fixed_radius_near_neighbors_grid,
       Reports the pairs of points closer than a distance delta with a uniform grid of cubic cells.,

       \details Given n points exposing x()\, y() and z() (convertible to FT) and a distance
       delta\, reports each pair (i\, j)\, i < j\, of points whose distance is strictly less than
       delta.

       Algorithm:
       - compute the axis-aligned bounding box of the points;
       - choose the side of the cells L = delta (1 + 1e-9) > delta\, so that two points closer
       than delta are in the same cell or in two adjacent cells;
       - fill the cells by a counting sort (as a CSR\, Compressed Sparse Row\, array): the cell of
       each point\, the prefix sums of the numbers of points per cell (offsets)\, then the indices
       of the points grouped by cell in one array. An empty cell costs two equal offsets\, no
       allocation;
       - for each occupied cell\, visit its own pairs and those with its 13 "forward" neighbour
       cells (half-shell)\, so that each pair of cells is visited once\, comparing squared
       distances;
       - sparse case: when the number of cells of the bounding box exceeds 2^26 (large box\, small
       delta)\, a hash map from the cells (i\, j\, k) to their points replaces the offsets.

       Time: O(n + K) expected for a bounded density\, K being the number of candidate pairs;
       O(n^2) in the worst case. Space: O(n + number of cells).

       The finder holds no data: each query builds its grid in local storage\, so a const
       finder can be queried concurrently.

       \tparam FT Floating-point number type (default: double).

       }
    */
    template <class FT = double>
    class T_Fixed_radius_near_neighbors_grid {
    public:
        //! A pair (i, j) of indices of points, i < j.
        using Pair = std::pair<unsigned, unsigned>;
        //! The pairs reported by a query.
        using Pairs = std::vector<Pair>;

        //! The pairs (i, j), i < j, of the points of pts (a range of objects with x(), y() and z() convertible to FT) closer than delta (strictly).
        template <class PointRange>
        Pairs operator()(const PointRange &pts, FT delta) const;

        //! Calls visitor(i, j, squared_distance) on each pair i < j of the points of pts closer than delta, in the order of operator().
        template <class PointRange, class Visitor>
        void for_each_pair(const PointRange &pts, FT delta, Visitor &&visitor) const;

        //! The same on the points point_at(0), ..., point_at(count - 1), without an intermediate container of points: their coordinates are converted to FT once, before the traversal.
        template <class PointAt, class Visitor>
        void for_each_pair(std::size_t count, FT delta, PointAt &&point_at,
                           Visitor &&visitor) const;

        //! Calls predicate(i, j, squared_distance) on each pair i < j of the points of pts closer than delta, in the order of operator(), until it returns true; returns whether it did.
        template <class PointRange, class Predicate>
        bool any_pair(const PointRange &pts, FT delta, Predicate &&predicate) const;

        //! The same on the points point_at(0), ..., point_at(count - 1), as for_each_pair.
        template <class PointAt, class Predicate>
        bool any_pair(std::size_t count, FT delta, PointAt &&point_at,
                      Predicate &&predicate) const;

    private:
        // The hash map of the occupied cells replaces the offsets above this number of cells of the box (~67 M)
        static constexpr uint64_t CELL_COUNT_LIMIT = uint64_t(1) << 26;

        // The 13 "forward" neighbour cells (dx, dy, dz), in the layout flat = ix + nx (iy + ny iz) (x fastest):
        // the offsets of {-1, 0, 1}^3 whose (dz, dy, dx) is lexicographically positive, i.e. whose change of flat
        // index dx + nx dy + nx ny dz is positive for any grid. With the pairs within a cell (j > i), they visit
        // each unordered pair of cells once (half-shell).
        static constexpr int kOffsets[13][3] = {
            {1, 0, 0},
            {-1, 1, 0},
            {0, 1, 0},
            {1, 1, 0},
            {-1, -1, 1},
            {0, -1, 1},
            {1, -1, 1},
            {-1, 0, 1},
            {0, 0, 1},
            {1, 0, 1},
            {-1, 1, 1},
            {0, 1, 1},
            {1, 1, 1}};

        using Coords = std::vector<std::array<FT, 3>>;

        template <class PointRange>
        static Coords coordinate_buffer(const PointRange &pts);

        template <class Predicate>
        bool query(const Coords &c, FT delta, Predicate &predicate) const;

        template <class Predicate>
        bool dense_query(const Coords &c, unsigned n,
                         FT xmin, FT ymin, FT zmin, FT L,
                         unsigned nx, unsigned ny, unsigned nz,
                         FT delta2, Predicate &predicate) const;

        template <class Predicate>
        bool sparse_query(const Coords &c, unsigned n,
                          FT xmin, FT ymin, FT zmin, FT L,
                          unsigned nx, unsigned ny, unsigned nz,
                          FT delta2, Predicate &predicate) const;

        template <class Predicate>
        static bool check_pair(const Coords &c, unsigned a, unsigned b,
                               FT delta2, Predicate &predicate);

        static unsigned cell_flat(const std::array<FT, 3> &p,
                                  FT xmin, FT ymin, FT zmin, FT L,
                                  unsigned nx, unsigned ny, unsigned nz);

        static std::array<unsigned, 3> cell_coords(const std::array<FT, 3> &p,
                                                   FT xmin, FT ymin, FT zmin, FT L,
                                                   unsigned nx, unsigned ny, unsigned nz);

    }; // end class T_Fixed_radius_near_neighbors_grid

    // operator()

    template <class FT>
    template <class PointRange>
    typename T_Fixed_radius_near_neighbors_grid<FT>::Pairs
    T_Fixed_radius_near_neighbors_grid<FT>::operator()(const PointRange &pts,
                                                       FT delta) const {
        Pairs out;
        for_each_pair(pts, delta, [&](unsigned first, unsigned second, FT) { out.emplace_back(first, second); });
        return out;
    }

    // for_each_pair: any_pair with a predicate that never stops the traversal

    template <class FT>
    template <class PointRange, class Visitor>
    void T_Fixed_radius_near_neighbors_grid<FT>::for_each_pair(
        const PointRange &pts, FT delta, Visitor &&visitor) const {
        any_pair(pts, delta, [&](unsigned first, unsigned second, FT squared_distance) {
            visitor(first, second, squared_distance);
            return false;
        });
    }

    template <class FT>
    template <class PointAt, class Visitor>
    void T_Fixed_radius_near_neighbors_grid<FT>::for_each_pair(
        std::size_t count, FT delta, PointAt &&point_at, Visitor &&visitor) const {
        any_pair(count, delta, point_at, [&](unsigned first, unsigned second, FT squared_distance) {
            visitor(first, second, squared_distance);
            return false;
        });
    }

    // any_pair

    template <class FT>
    template <class PointRange, class Predicate>
    bool T_Fixed_radius_near_neighbors_grid<FT>::any_pair(
        const PointRange &pts, FT delta, Predicate &&predicate) const {
        const Coords c = coordinate_buffer(pts);
        return query(c, delta, predicate);
    }

    template <class FT>
    template <class PointAt, class Predicate>
    bool T_Fixed_radius_near_neighbors_grid<FT>::any_pair(
        std::size_t count, FT delta, PointAt &&point_at, Predicate &&predicate) const {
        Coords c;
        c.reserve(count);
        for (std::size_t i = 0; i < count; ++i) {
            const auto &p = point_at(i);
            c.push_back({static_cast<FT>(p.x()), static_cast<FT>(p.y()),
                         static_cast<FT>(p.z())});
        }
        return query(c, delta, predicate);
    }

    template <class FT>
    template <class PointRange>
    typename T_Fixed_radius_near_neighbors_grid<FT>::Coords
    T_Fixed_radius_near_neighbors_grid<FT>::coordinate_buffer(const PointRange &pts) {
        // Materialise coordinates once for random-access traversal.
        Coords c;
        c.reserve(64);
        for (const auto &p : pts)
            c.push_back({static_cast<FT>(p.x()),
                         static_cast<FT>(p.y()),
                         static_cast<FT>(p.z())});
        return c;
    }

    template <class FT>
    template <class Predicate>
    bool T_Fixed_radius_near_neighbors_grid<FT>::query(
        const Coords &c, FT delta, Predicate &predicate) const {
        const unsigned n = static_cast<unsigned>(c.size());
        if (n < 2 || delta <= FT(0))
            return false;

        // The axis-aligned bounding box of the points
        FT xmin = c[0][0], xmax = xmin;
        FT ymin = c[0][1], ymax = ymin;
        FT zmin = c[0][2], zmax = zmin;
        for (unsigned i = 1; i < n; ++i) {
            if (c[i][0] < xmin)
                xmin = c[i][0];
            else if (c[i][0] > xmax)
                xmax = c[i][0];
            if (c[i][1] < ymin)
                ymin = c[i][1];
            else if (c[i][1] > ymax)
                ymax = c[i][1];
            if (c[i][2] < zmin)
                zmin = c[i][2];
            else if (c[i][2] > zmax)
                zmax = c[i][2];
        }

        // Cell side strictly > delta: guarantees every pair within delta is
        // in the same cell or immediately adjacent cells.
        const FT L = delta * (FT(1) + FT(1e-9));

        // Grid extents: at least 1 in each axis (handles degenerate / flat input).
        auto dim = [&](FT lo, FT hi) -> unsigned {
            const FT span = hi - lo;
            if (span <= FT(0))
                return 1u;
            const long long d =
                static_cast<long long>(std::ceil(static_cast<double>(span / L)));
            return (d <= 0) ? 1u : static_cast<unsigned>(d);
        };

        const unsigned nx = dim(xmin, xmax);
        const unsigned ny = dim(ymin, ymax);
        const unsigned nz = dim(zmin, zmax);

        const uint64_t N64 = static_cast<uint64_t>(nx) * ny * nz;
        const FT delta2 = delta * delta;

        if (N64 > CELL_COUNT_LIMIT)
            return sparse_query(c, n, xmin, ymin, zmin, L, nx, ny, nz, delta2, predicate);
        return dense_query(c, n, xmin, ymin, zmin, L, nx, ny, nz, delta2, predicate);
    }

    // Shared helpers

    template <class FT>
    template <class Predicate>
    bool T_Fixed_radius_near_neighbors_grid<FT>::check_pair(
        const Coords &c, unsigned a, unsigned b, FT delta2, Predicate &predicate) {
        const FT dx = c[a][0] - c[b][0];
        const FT dy = c[a][1] - c[b][1];
        const FT dz = c[a][2] - c[b][2];
        const FT distance2 = dx * dx + dy * dy + dz * dz;
        if (distance2 < delta2) {
            if (a < b)
                return predicate(a, b, distance2);
            return predicate(b, a, distance2);
        }
        return false;
    }

    template <class FT>
    unsigned T_Fixed_radius_near_neighbors_grid<FT>::cell_flat(
        const std::array<FT, 3> &p,
        FT xmin, FT ymin, FT zmin, FT L,
        unsigned nx, unsigned ny, unsigned nz) {
        const auto cc = cell_coords(p, xmin, ymin, zmin, L, nx, ny, nz);
        return cc[0] + nx * (cc[1] + ny * cc[2]);
    }

    template <class FT>
    std::array<unsigned, 3>
    T_Fixed_radius_near_neighbors_grid<FT>::cell_coords(
        const std::array<FT, 3> &p,
        FT xmin, FT ymin, FT zmin, FT L,
        unsigned nx, unsigned ny, unsigned nz) {
        auto idx = [&](FT val, FT lo, unsigned m) -> unsigned {
            long long k = static_cast<long long>(
                std::floor(static_cast<double>((val - lo) / L)));
            if (k < 0)
                k = 0;
            if (k >= static_cast<long long>(m))
                k = static_cast<long long>(m) - 1;
            return static_cast<unsigned>(k);
        };
        return {idx(p[0], xmin, nx),
                idx(p[1], ymin, ny),
                idx(p[2], zmin, nz)};
    }

    // Dense CSR-bucket path

    template <class FT>
    template <class Predicate>
    bool
    T_Fixed_radius_near_neighbors_grid<FT>::dense_query(
        const Coords &c, unsigned n,
        FT xmin, FT ymin, FT zmin, FT L,
        unsigned nx, unsigned ny, unsigned nz,
        FT delta2, Predicate &predicate) const {
        const unsigned N = static_cast<unsigned>(
            static_cast<uint64_t>(nx) * ny * nz);

        // Pass 1: cell index per point and per-cell counts (staggered by 1).
        std::vector<unsigned> cell_of(n);
        std::vector<unsigned> offset(N + 1, 0u);
        for (unsigned i = 0; i < n; ++i) {
            const unsigned cf = cell_flat(c[i], xmin, ymin, zmin, L, nx, ny, nz);
            cell_of[i] = cf;
            ++offset[cf + 1];
        }

        // Prefix sums: offset[k] is the start of cell k's bucket.
        for (unsigned k = 1; k <= N; ++k)
            offset[k] += offset[k - 1];

        // Scatter in reverse input order using the prefix ends as cursors. Each
        // bucket retains ascending input order, exactly as the forward-head method.
        std::vector<unsigned> bucket(n);
        for (unsigned i = n; i > 0; --i)
            bucket[--offset[cell_of[i - 1] + 1]] = i - 1;
        // Cursor k+1 is now the start of cell k; reuse the same offset buffer.
        for (unsigned k = 0; k < N; ++k)
            offset[k] = offset[k + 1];
        offset[N] = n;

        for (unsigned cz = 0; cz < nz; ++cz)
            for (unsigned cy = 0; cy < ny; ++cy)
                for (unsigned cx = 0; cx < nx; ++cx) {
                    const unsigned self = cx + nx * (cy + ny * cz);
                    const unsigned sa = offset[self];
                    const unsigned sb = offset[self + 1];
                    if (sa == sb)
                        continue; // empty cell

                    // Intra-cell pairs (j strictly after i in bucket).
                    for (unsigned ai = sa; ai < sb; ++ai)
                        for (unsigned bi = ai + 1; bi < sb; ++bi)
                            if (check_pair(c, bucket[ai], bucket[bi], delta2, predicate))
                                return true;

                    // 13 forward neighbour cells.
                    for (const auto &off : kOffsets) {
                        const int nx_ = static_cast<int>(cx) + off[0];
                        const int ny_ = static_cast<int>(cy) + off[1];
                        const int nz_ = static_cast<int>(cz) + off[2];
                        if (nx_ < 0 || ny_ < 0 || nz_ < 0)
                            continue;
                        if (static_cast<unsigned>(nx_) >= nx)
                            continue;
                        if (static_cast<unsigned>(ny_) >= ny)
                            continue;
                        if (static_cast<unsigned>(nz_) >= nz)
                            continue;

                        const unsigned nb = static_cast<unsigned>(nx_) + nx * (static_cast<unsigned>(ny_) + ny * static_cast<unsigned>(nz_));
                        const unsigned na = offset[nb];
                        const unsigned nbe = offset[nb + 1];

                        for (unsigned ai = sa; ai < sb; ++ai)
                            for (unsigned bi = na; bi < nbe; ++bi)
                                if (check_pair(c, bucket[ai], bucket[bi], delta2, predicate))
                                    return true;
                    }
                }
        return false;
    }

    // Sparse unordered_map fallback

    template <class FT>
    template <class Predicate>
    bool
    T_Fixed_radius_near_neighbors_grid<FT>::sparse_query(
        const Coords &c, unsigned n,
        FT xmin, FT ymin, FT zmin, FT L,
        unsigned nx, unsigned ny, unsigned nz,
        FT delta2, Predicate &predicate) const {
        // Pack (ix, iy, iz) into a 64-bit key: 21 bits per axis, at most 2M cells per axis.
        auto pack = [](unsigned ix, unsigned iy, unsigned iz) -> uint64_t {
            return (static_cast<uint64_t>(ix) & 0x1FFFFFu) | ((static_cast<uint64_t>(iy) & 0x1FFFFFu) << 21) | ((static_cast<uint64_t>(iz) & 0x1FFFFFu) << 42);
        };

        // The points of each occupied cell.
        std::unordered_map<uint64_t, std::vector<unsigned>> cells;
        cells.reserve(n);

        for (unsigned i = 0; i < n; ++i) {
            const auto cid = cell_coords(c[i], xmin, ymin, zmin, L, nx, ny, nz);
            cells[pack(cid[0], cid[1], cid[2])].push_back(i);
        }

        for (const auto &[key, self_pts] : cells) {
            const unsigned cx = static_cast<unsigned>(key & 0x1FFFFFu);
            const unsigned cy = static_cast<unsigned>((key >> 21) & 0x1FFFFFu);
            const unsigned cz = static_cast<unsigned>((key >> 42) & 0x1FFFFFu);

            // Intra-cell pairs.
            for (unsigned ai = 0; ai < self_pts.size(); ++ai)
                for (unsigned bi = ai + 1; bi < self_pts.size(); ++bi)
                    if (check_pair(c, self_pts[ai], self_pts[bi], delta2, predicate))
                        return true;

            // 13 forward neighbour cells.
            for (const auto &off : kOffsets) {
                const int nx_ = static_cast<int>(cx) + off[0];
                const int ny_ = static_cast<int>(cy) + off[1];
                const int nz_ = static_cast<int>(cz) + off[2];
                if (nx_ < 0 || ny_ < 0 || nz_ < 0)
                    continue;
                if (static_cast<unsigned>(nx_) >= nx)
                    continue;
                if (static_cast<unsigned>(ny_) >= ny)
                    continue;
                if (static_cast<unsigned>(nz_) >= nz)
                    continue;

                const uint64_t nkey = pack(static_cast<unsigned>(nx_),
                                           static_cast<unsigned>(ny_),
                                           static_cast<unsigned>(nz_));
                const auto it = cells.find(nkey);
                if (it == cells.end())
                    continue;

                for (unsigned a : self_pts)
                    for (unsigned b : it->second)
                        if (check_pair(c, a, b, delta2, predicate))
                            return true;
            }
        }
        return false;
    }

} // namespace SBL::GT

#endif // _SBL_GT_FIXED_RADIUS_NEAR_NEIGHBORS_GRID_HPP_
