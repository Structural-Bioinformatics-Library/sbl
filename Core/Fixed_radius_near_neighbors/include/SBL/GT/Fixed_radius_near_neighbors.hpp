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
#ifndef _SBL_GT_FIXED_RADIUS_NEAR_NEIGHBORS_HPP_
#define _SBL_GT_FIXED_RADIUS_NEAR_NEIGHBORS_HPP_

/**
   \file Fixed_radius_near_neighbors.hpp
   \brief What the finders of the package have in common: the concept FixedRadiusNearNeighbors.
   \author F. Cazals and G. Carriere and N. Feyeux and S. Guo
   \details
   <b>Namespace</b>: SBL::GT\n

   A finder reports the pairs of points closer than a distance delta (the fixed radius), without
   visiting the n(n-1)/2 pairs: the non-bonded terms of a potential energy (Lennard-Jones,
   Coulomb with a cutoff) or a clash check only need these pairs.

   The points are indexed 0, ..., n-1; a pair is reported as (i, j) with i < j.
*/

#include <concepts>
#include <cstddef>
#include <utility>

namespace SBL::GT {

    //! A pair (i, j), i < j, of indices of points closer than the radius.
    using Near_neighbors_pair = std::pair<unsigned, unsigned>;

    //! A point given by its three coordinates, as returned by the point accessors of the finders.
    template <class FT>
    struct T_Point_xyz {
        FT m_x, m_y, m_z;

        FT x(void) const { return m_x; }
        FT y(void) const { return m_y; }
        FT z(void) const { return m_z; }
    };

    /**
       \brief What a finder must provide.

       \details The pairs are those i < j of the points point_at(0), ..., point_at(count - 1)
       closer than delta (strictly), each pair once; point_at(i) returns an object with x(), y()
       and z().
       - finder.for_each_pair(count, delta, point_at, visitor) calls
       visitor(i, j, squared_distance) on each pair;
       - finder.any_pair(count, delta, point_at, predicate) calls
       predicate(i, j, squared_distance) on the pairs until it returns true, and returns whether
       it did.

       The finder is not const: a finder with a state (a Verlet list) updates it in the call.
    */
    template <class Finder, class FT>
    concept FixedRadiusNearNeighbors = requires(Finder &finder, std::size_t count, FT delta,
                                                T_Point_xyz<FT> (*point_at)(std::size_t),
                                                void (*visitor)(unsigned, unsigned, FT),
                                                bool (*predicate)(unsigned, unsigned, FT)) {
        finder.for_each_pair(count, delta, point_at, visitor);
        { finder.any_pair(count, delta, point_at, predicate) } -> std::convertible_to<bool>;
    };

} // namespace SBL::GT

#endif // _SBL_GT_FIXED_RADIUS_NEAR_NEIGHBORS_HPP_
