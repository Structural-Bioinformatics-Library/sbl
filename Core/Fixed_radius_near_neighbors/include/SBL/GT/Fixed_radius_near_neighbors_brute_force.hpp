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
// Author(s)     : Nelson Feyeux
// Contact       : sbl-contact@inria.fr
//
//
#ifndef _SBL_GT_FIXED_RADIUS_NEAR_NEIGHBORS_BRUTE_FORCE_HPP_
#define _SBL_GT_FIXED_RADIUS_NEAR_NEIGHBORS_BRUTE_FORCE_HPP_

/**
   \file Fixed_radius_near_neighbors_brute_force.hpp
   \brief Fixed-radius near neighbors by brute force: the n(n-1)/2 pairs of points.
   \author N. Feyeux
   \details
   <b>Namespace</b>: SBL::GT\n
*/

#include <SBL/GT/Fixed_radius_near_neighbors.hpp>

#include <array>
#include <cstddef>
#include <vector>

namespace SBL::GT {

    /**
       \sbl_add_package_main_class{Fixed_radius_near_neighbors, T_Fixed_radius_near_neighbors_brute_force,
       Reports the pairs of points closer than a distance delta by visiting the n(n-1)/2 pairs.,

       \details The coordinates of the points are copied once into a contiguous array\, then the
       pairs (i\, j)\, i < j\, are visited by increasing i\, then increasing j\, and those whose
       squared distance is strictly less than delta^2 are reported.

       Time: O(n^2)\, without any data structure to build: faster than the grid for a few thousand
       points (a box hardly larger than delta\, where most pairs are reported anyway)\, much slower
       for large systems (about 20 times for 100 000 points\, delta = 8 angstroms). Also an
       independent reference for the other finders.

       \tparam FT Floating-point number type (default: double).

       }
    */
    template <class FT = double>
    class T_Fixed_radius_near_neighbors_brute_force {
    public:
        //! A pair (i, j) of indices of points, i < j.
        using Pair = Near_neighbors_pair;
        //! The pairs reported by a query.
        using Pairs = std::vector<Pair>;

    public:
        //! The pairs (i, j), i < j, of the points of pts (a range of objects with x(), y() and z() convertible to FT) closer than delta (strictly).
        template <class PointRange>
        Pairs operator()(const PointRange &pts, FT delta) const;

        //! Calls visitor(i, j, squared_distance) on each pair i < j of the points point_at(0), ..., point_at(count - 1) closer than delta.
        template <class PointAt, class Visitor>
        void for_each_pair(std::size_t count, FT delta, PointAt &&point_at, Visitor &&visitor) const;

        //! Calls predicate(i, j, squared_distance) on each pair i < j of the points point_at(0), ..., point_at(count - 1) closer than delta, until it returns true; returns whether it did.
        template <class PointAt, class Predicate>
        bool any_pair(std::size_t count, FT delta, PointAt &&point_at, Predicate &&predicate) const;

    }; // end class T_Fixed_radius_near_neighbors_brute_force

    template <class FT>
    template <class PointRange>
    typename T_Fixed_radius_near_neighbors_brute_force<FT>::Pairs T_Fixed_radius_near_neighbors_brute_force<FT>::operator()(const PointRange &pts, FT delta) const {
        // The points of the range, indexed
        std::vector<T_Point_xyz<FT>> points;
        for (const auto &p : pts)
            points.push_back(T_Point_xyz<FT>{static_cast<FT>(p.x()), static_cast<FT>(p.y()), static_cast<FT>(p.z())});
        Pairs pairs;
        for_each_pair(points.size(), delta, [&](std::size_t i) { return points[i]; }, [&](unsigned i, unsigned j, FT) { pairs.emplace_back(i, j); });
        return pairs;
    }

    // any_pair with a predicate that never stops the traversal
    template <class FT>
    template <class PointAt, class Visitor>
    void T_Fixed_radius_near_neighbors_brute_force<FT>::for_each_pair(std::size_t count, FT delta, PointAt &&point_at, Visitor &&visitor) const {
        any_pair(count, delta, point_at, [&](unsigned i, unsigned j, FT squared_distance) {
            visitor(i, j, squared_distance);
            return false;
        });
    }

    template <class FT>
    template <class PointAt, class Predicate>
    bool T_Fixed_radius_near_neighbors_brute_force<FT>::any_pair(std::size_t count, FT delta, PointAt &&point_at, Predicate &&predicate) const {
        if (count < 2 || delta <= FT(0))
            return false;

        // The coordinates, contiguous, read once
        std::vector<std::array<FT, 3>> c(count);
        for (std::size_t i = 0; i < count; ++i) {
            const auto &p = point_at(i);
            c[i] = {static_cast<FT>(p.x()), static_cast<FT>(p.y()), static_cast<FT>(p.z())};
        }

        const FT squared_delta = delta * delta;
        for (std::size_t i = 0; i + 1 < count; ++i)
            for (std::size_t j = i + 1; j < count; ++j) {
                const FT dx = c[j][0] - c[i][0], dy = c[j][1] - c[i][1], dz = c[j][2] - c[i][2];
                const FT squared_distance = dx * dx + dy * dy + dz * dz;
                if (squared_distance < squared_delta && predicate(static_cast<unsigned>(i), static_cast<unsigned>(j), squared_distance))
                    return true;
            }
        return false;
    }

} // namespace SBL::GT

#endif // _SBL_GT_FIXED_RADIUS_NEAR_NEIGHBORS_BRUTE_FORCE_HPP_
