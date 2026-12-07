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
#ifndef _SBL_GT_FIXED_RADIUS_NEAR_NEIGHBORS_KD_TREE_HPP_
#define _SBL_GT_FIXED_RADIUS_NEAR_NEIGHBORS_KD_TREE_HPP_

/**
   \file Fixed_radius_near_neighbors_kd_tree.hpp
   \brief Fixed-radius near neighbors by range queries (CGAL::Fuzzy_sphere) in a CGAL::Kd_tree of the points.
   \author F. Cazals and G. Carriere and N. Feyeux and S. Guo
   \details
   <b>Namespace</b>: SBL::GT\n

   Gathers the range search of T_Polypeptide_chain_contacts_finder::collect_non_covalent_contacts
   (package \sbl_ref_package{Protein_representation}), there done on the heavy atoms of a
   polypeptide chain and reported as pairs of residues: here on any points, reported as pairs of
   point indices.
*/

#include <SBL/GT/Fixed_radius_near_neighbors.hpp>

// https://doc.cgal.org/latest/Spatial_searching/index.html
#include <CGAL/Kd_tree.h>
#include <CGAL/Search_traits.h>
#include <CGAL/Fuzzy_sphere.h>

#include <algorithm>
#include <cstddef>
#include <iterator>
#include <vector>

namespace SBL::GT {

    /**
       \brief Point of the kd-tree: the coordinates of a point and its index.

       \details The index traces a geometric neighbour back to its point, as the pointer to the
       Atom of T_Point_xyz_with_atom in Polypeptide_chain_contacts_finder.hpp.
    */
    template <class FT>
    class T_Point_xyz_with_index {
    public:
        FT vec[3];
        unsigned m_index;

    public:
        T_Point_xyz_with_index(void) : vec{0, 0, 0}, m_index(0) {}

        T_Point_xyz_with_index(const FT &x, const FT &y, const FT &z, unsigned index) : vec{x, y, z}, m_index(index) {}

        const FT &x(void) const { return vec[0]; }
        const FT &y(void) const { return vec[1]; }
        const FT &z(void) const { return vec[2]; }

        unsigned get_index(void) const { return m_index; }

        bool operator==(const T_Point_xyz_with_index &p) const {
            return x() == p.x() && y() == p.y() && z() == p.z();
        }

        bool operator!=(const T_Point_xyz_with_index &p) const {
            return !(*this == p);
        }

    }; // end class T_Point_xyz_with_index

    //! Iterator on the coordinates of a T_Point_xyz_with_index, for the CGAL search traits.
    template <class FT>
    struct T_Construct_coord_iterator_with_index {
        using result_type = const FT *;

        const FT *operator()(const T_Point_xyz_with_index<FT> &p) const {
            return static_cast<const FT *>(p.vec);
        }

        const FT *operator()(const T_Point_xyz_with_index<FT> &p, int) const {
            return static_cast<const FT *>(p.vec + 3);
        }

    }; // end struct T_Construct_coord_iterator_with_index

    /**
       \sbl_add_package_main_class{Fixed_radius_near_neighbors, T_Fixed_radius_near_neighbors_kd_tree,
       Reports the pairs of points closer than a distance delta by range queries in a kd-tree.,

       \details Each query builds a CGAL::Kd_tree of the points (the kd-tree is the data
       structure)\, then searches it with a CGAL::Fuzzy_sphere centered at each point i (the
       range query)\, and keeps the neighbours j > i of i closer than delta.

       The fuzziness epsilon of CGAL::Fuzzy_sphere(center\, r\, epsilon) is additive: the points
       closer than r - epsilon are reported\, those farther than r + epsilon are not\, those in
       between may be. It lets the search report a whole node of the tree whose box is inside the
       ball of radius r + epsilon\, and skip one whose box is outside the ball of radius
       r - epsilon\, without going down to the leaves. The radius of the query is
       r = delta + epsilon\, so that every point closer than delta is reported\, and the candidates
       are filtered with the exact squared distance: the pairs are exact for any epsilon >= 0\,
       epsilon trading the cost of the search against the number of candidates filtered out
       (Polypeptide_chain_contacts_finder.hpp queries with r = delta and epsilon = 2\, without
       filtering: approximate contacts).

       The neighbours of a point i are visited by increasing index j.

       Building the tree is O(n log n)\, and each query is O(log n + k) on average\, k being the
       number of candidates reported.

       \tparam FT Floating-point number type (default: double).

       }
    */
    template <class FT = double>
    class T_Fixed_radius_near_neighbors_kd_tree {
    private:
        // The types of the range search, adapted from the CGAL example of a range query
        using Point_xyz_with_index = T_Point_xyz_with_index<FT>;
        using Construct_coord_iterator = T_Construct_coord_iterator_with_index<FT>;
        using D = CGAL::Dimension_tag<3>;
        using Search_traits = CGAL::Search_traits<FT, Point_xyz_with_index, const FT *, Construct_coord_iterator, D>;
        using Kd_tree = CGAL::Kd_tree<Search_traits>;
        using Fuzzy_sphere = CGAL::Fuzzy_sphere<Search_traits>;

    public:
        //! A pair (i, j) of indices of points, i < j.
        using Pair = Near_neighbors_pair;
        //! The pairs reported by a query.
        using Pairs = std::vector<Pair>;

    public:
        explicit T_Fixed_radius_near_neighbors_kd_tree(const FT &epsilon = 0) : m_epsilon(epsilon) {}

        const FT &get_epsilon(void) const {
            return m_epsilon;
        }

        //! The pairs (i, j), i < j, of the points of pts (a range of objects with x(), y() and z() convertible to FT) closer than delta (strictly).
        template <class PointRange>
        Pairs operator()(const PointRange &pts, FT delta) const;

        //! Calls visitor(i, j, squared_distance) on each pair i < j of the points point_at(0), ..., point_at(count - 1) closer than delta.
        template <class PointAt, class Visitor>
        void for_each_pair(std::size_t count, FT delta, PointAt &&point_at, Visitor &&visitor) const;

        //! Calls predicate(i, j, squared_distance) on each pair i < j of the points point_at(0), ..., point_at(count - 1) closer than delta, until it returns true; returns whether it did.
        template <class PointAt, class Predicate>
        bool any_pair(std::size_t count, FT delta, PointAt &&point_at, Predicate &&predicate) const;

    private:
        FT m_epsilon;

    }; // end class T_Fixed_radius_near_neighbors_kd_tree

    template <class FT>
    template <class PointRange>
    typename T_Fixed_radius_near_neighbors_kd_tree<FT>::Pairs T_Fixed_radius_near_neighbors_kd_tree<FT>::operator()(const PointRange &pts, FT delta) const {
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
    void T_Fixed_radius_near_neighbors_kd_tree<FT>::for_each_pair(std::size_t count, FT delta, PointAt &&point_at, Visitor &&visitor) const {
        any_pair(count, delta, point_at, [&](unsigned i, unsigned j, FT squared_distance) {
            visitor(i, j, squared_distance);
            return false;
        });
    }

    template <class FT>
    template <class PointAt, class Predicate>
    bool T_Fixed_radius_near_neighbors_kd_tree<FT>::any_pair(std::size_t count, FT delta, PointAt &&point_at, Predicate &&predicate) const {
        if (count < 2 || delta <= FT(0))
            return false;

        std::vector<Point_xyz_with_index> points;
        points.reserve(count);
        for (std::size_t i = 0; i < count; ++i) {
            const auto &p = point_at(i);
            points.emplace_back(static_cast<FT>(p.x()), static_cast<FT>(p.y()), static_cast<FT>(p.z()), static_cast<unsigned>(i));
        }
        Kd_tree tree(points.begin(), points.end());
        tree.build();

        // Radius delta + epsilon: the points closer than delta are among the candidates
        const FT radius = delta + m_epsilon;
        const FT squared_delta = delta * delta;
        std::vector<Point_xyz_with_index> candidates;
        for (const Point_xyz_with_index &p : points) {
            candidates.clear();
            tree.search(std::back_inserter(candidates), Fuzzy_sphere(p, radius, m_epsilon));
            std::sort(candidates.begin(), candidates.end(), [](const Point_xyz_with_index &a, const Point_xyz_with_index &b) { return a.get_index() < b.get_index(); });
            for (const Point_xyz_with_index &q : candidates) {
                if (q.get_index() <= p.get_index())
                    continue;
                const FT dx = q.x() - p.x(), dy = q.y() - p.y(), dz = q.z() - p.z();
                const FT squared_distance = dx * dx + dy * dy + dz * dz;
                if (squared_distance < squared_delta && predicate(p.get_index(), q.get_index(), squared_distance))
                    return true;
            }
        }
        return false;
    }

} // namespace SBL::GT

#endif // _SBL_GT_FIXED_RADIUS_NEAR_NEIGHBORS_KD_TREE_HPP_
