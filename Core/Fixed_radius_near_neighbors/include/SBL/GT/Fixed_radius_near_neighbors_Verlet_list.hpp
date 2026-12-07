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
// Author(s)     : Frederic Cazals
//                 Guillaume Carriere
//                 Nelson Feyeux
//                 Sikao Guo
// Contact       : sbl-contact@inria.fr
//
//
#ifndef _SBL_GT_FIXED_RADIUS_NEAR_NEIGHBORS_VERLET_LIST_HPP_
#define _SBL_GT_FIXED_RADIUS_NEAR_NEIGHBORS_VERLET_LIST_HPP_

/**
   \file Fixed_radius_near_neighbors_Verlet_list.hpp
   \brief Fixed-radius near neighbors with a Verlet list: the pairs closer than delta plus a skin, rebuilt when the points have moved too much.
   \author F. Cazals and G. Carriere and N. Feyeux and S. Guo
   \details
   <b>Namespace</b>: SBL::GT\n
*/

#include <SBL/GT/Fixed_radius_near_neighbors.hpp>
#include <SBL/GT/Fixed_radius_near_neighbors_grid.hpp>

#include <cstddef>
#include <utility>
#include <vector>

namespace SBL::GT {

    /**
       \sbl_add_package_main_class{Fixed_radius_near_neighbors, T_Fixed_radius_near_neighbors_Verlet_list,
       Reports the pairs of points closer than a distance delta with a Verlet list.,

       \details A Verlet list stores the pairs of points closer than delta + skin in the
       reference positions\, those of its last build. While no point has moved by more than
       skin / 2 from its reference position\, two points closer than delta were closer than
       delta + skin in the reference positions: the pairs are among those of the list\, filtered
       with the current positions.

       Each query checks the displacements\, O(n)\, and rebuilds the list with ListBuilder (radius
       delta + skin) when one of them exceeds skin / 2\, or when delta or the number of points
       changed. Between two rebuilds\, a query costs O(size of the list). This suits a sequence
       of close conformations (minimization\, molecular dynamics\, small steps of a path)\, less a
       sequence of unrelated ones.

       The skin s >= 0 trades the length of the list (the pairs closer than delta + s\, filtered at
       each query) against the frequency of the rebuilds (when a point has moved by more than
       s / 2); 1 to 2 angstroms is usual in molecular dynamics.

       The list refers to the points by their indices: the point i of a query must be the point i
       of the previous ones. If the indices change with the same number of points (other
       particles\, another order)\, call invalidate().

       Unlike the grid\, the finder has a state\, updated by the queries (non const): one finder
       per thread.

       \tparam FT Floating-point number type (default: double).

       \tparam ListBuilder The finder building the list (T_Fixed_radius_near_neighbors_grid by default)

       }
    */
    template <class FT = double, class ListBuilder = T_Fixed_radius_near_neighbors_grid<FT>>
    class T_Fixed_radius_near_neighbors_Verlet_list {
    public:
        using List_builder = ListBuilder;
        //! A pair (i, j) of indices of points, i < j.
        using Pair = Near_neighbors_pair;
        //! The pairs reported by a query.
        using Pairs = std::vector<Pair>;

    public:
        explicit T_Fixed_radius_near_neighbors_Verlet_list(const FT &skin, const List_builder &list_builder = List_builder())
            : m_skin(skin), m_list_builder(list_builder) {}

        const FT &get_skin(void) const {
            return m_skin;
        }

        //! The pairs (i, j), i < j, of the points of pts (a range of objects with x(), y() and z() convertible to FT) closer than delta (strictly); rebuilds the list first if needed.
        template <class PointRange>
        Pairs operator()(const PointRange &pts, FT delta);

        //! Calls visitor(i, j, squared_distance) on each pair i < j of the points point_at(0), ..., point_at(count - 1) closer than delta; rebuilds the list first if needed.
        template <class PointAt, class Visitor>
        void for_each_pair(std::size_t count, FT delta, PointAt &&point_at, Visitor &&visitor);

        //! Calls predicate(i, j, squared_distance) on each pair i < j of the points point_at(0), ..., point_at(count - 1) closer than delta, until it returns true; returns whether it did. Rebuilds the list first if needed.
        template <class PointAt, class Predicate>
        bool any_pair(std::size_t count, FT delta, PointAt &&point_at, Predicate &&predicate);

        //! Forces a rebuild of the list at the next query.
        void invalidate(void) {
            m_is_valid = false;
        }

        //! Number of builds of the list since the construction.
        unsigned get_number_of_builds(void) const {
            return m_number_of_builds;
        }

        //! Number of pairs in the list (the candidates).
        std::size_t get_list_size(void) const {
            return m_neighbors.size();
        }

    private:
        //! Whether a point has moved by more than skin / 2 from its reference position (m_points: the current positions).
        bool is_rebuild_needed(FT delta) const;

        //! Stores the pairs closer than delta + skin in the current positions, which become the reference positions.
        void build(FT delta);

    private:
        FT m_skin;
        List_builder m_list_builder;
        FT m_delta = 0;                                  // the radius of the last build
        std::vector<T_Point_xyz<FT>> m_reference_points; // the points at the last build
        std::vector<T_Point_xyz<FT>> m_points;           // the points of the current query

        // The list, compressed: the neighbours j > i of the point i are
        // m_neighbors[m_offsets[i]], ..., m_neighbors[m_offsets[i + 1] - 1]
        std::vector<std::size_t> m_offsets;
        std::vector<unsigned> m_neighbors;

        bool m_is_valid = false;
        unsigned m_number_of_builds = 0;

    }; // end class T_Fixed_radius_near_neighbors_Verlet_list

    template <class FT, class ListBuilder>
    template <class PointRange>
    typename T_Fixed_radius_near_neighbors_Verlet_list<FT, ListBuilder>::Pairs T_Fixed_radius_near_neighbors_Verlet_list<FT, ListBuilder>::operator()(const PointRange &pts, FT delta) {
        // The points of the range, indexed
        std::vector<T_Point_xyz<FT>> points;
        for (const auto &p : pts)
            points.push_back(T_Point_xyz<FT>{static_cast<FT>(p.x()), static_cast<FT>(p.y()), static_cast<FT>(p.z())});
        Pairs pairs;
        for_each_pair(points.size(), delta, [&](std::size_t i) { return points[i]; }, [&](unsigned i, unsigned j, FT) { pairs.emplace_back(i, j); });
        return pairs;
    }

    // any_pair with a predicate that never stops the traversal
    template <class FT, class ListBuilder>
    template <class PointAt, class Visitor>
    void T_Fixed_radius_near_neighbors_Verlet_list<FT, ListBuilder>::for_each_pair(std::size_t count, FT delta, PointAt &&point_at, Visitor &&visitor) {
        any_pair(count, delta, point_at, [&](unsigned i, unsigned j, FT squared_distance) {
            visitor(i, j, squared_distance);
            return false;
        });
    }

    template <class FT, class ListBuilder>
    template <class PointAt, class Predicate>
    bool T_Fixed_radius_near_neighbors_Verlet_list<FT, ListBuilder>::any_pair(std::size_t count, FT delta, PointAt &&point_at, Predicate &&predicate) {
        if (count < 2 || delta <= FT(0))
            return false;

        m_points.resize(count);
        for (std::size_t i = 0; i < count; ++i) {
            const auto &p = point_at(i);
            m_points[i] = T_Point_xyz<FT>{static_cast<FT>(p.x()), static_cast<FT>(p.y()), static_cast<FT>(p.z())};
        }
        if (is_rebuild_needed(delta))
            build(delta);

        // The pairs of the list, filtered with the current positions
        const FT squared_delta = delta * delta;
        for (std::size_t i = 0; i + 1 < count; ++i)
            for (std::size_t k = m_offsets[i]; k < m_offsets[i + 1]; ++k) {
                const unsigned j = m_neighbors[k];
                const FT dx = m_points[j].x() - m_points[i].x(), dy = m_points[j].y() - m_points[i].y(), dz = m_points[j].z() - m_points[i].z();
                const FT squared_distance = dx * dx + dy * dy + dz * dz;
                if (squared_distance < squared_delta && predicate(static_cast<unsigned>(i), j, squared_distance))
                    return true;
            }
        return false;
    }

    template <class FT, class ListBuilder>
    bool T_Fixed_radius_near_neighbors_Verlet_list<FT, ListBuilder>::is_rebuild_needed(FT delta) const {
        if (!m_is_valid || delta != m_delta || m_points.size() != m_reference_points.size())
            return true;
        const FT squared_half_skin = m_skin * m_skin / 4;
        for (std::size_t i = 0; i < m_points.size(); ++i) {
            const FT dx = m_points[i].x() - m_reference_points[i].x(), dy = m_points[i].y() - m_reference_points[i].y(), dz = m_points[i].z() - m_reference_points[i].z();
            if (dx * dx + dy * dy + dz * dz > squared_half_skin)
                return true;
        }
        return false;
    }

    template <class FT, class ListBuilder>
    void T_Fixed_radius_near_neighbors_Verlet_list<FT, ListBuilder>::build(FT delta) {
        const std::size_t count = m_points.size();
        std::vector<std::pair<unsigned, unsigned>> pairs;
        m_list_builder.for_each_pair(count, delta + m_skin, [&](std::size_t i) { return m_points[i]; }, [&](unsigned i, unsigned j, FT) { pairs.emplace_back(i, j); });

        // Counting sort of the pairs by their first point: m_offsets, then m_neighbors
        m_offsets.assign(count + 1, 0);
        for (const auto &[i, j] : pairs)
            ++m_offsets[i + 1];
        for (std::size_t i = 0; i < count; ++i)
            m_offsets[i + 1] += m_offsets[i];
        m_neighbors.resize(pairs.size());
        std::vector<std::size_t> next(m_offsets.begin(), m_offsets.end() - 1);
        for (const auto &[i, j] : pairs)
            m_neighbors[next[i]++] = j;

        m_reference_points = m_points;
        m_delta = delta;
        m_is_valid = true;
        ++m_number_of_builds;
    }

} // namespace SBL::GT

#endif // _SBL_GT_FIXED_RADIUS_NEAR_NEIGHBORS_VERLET_LIST_HPP_
