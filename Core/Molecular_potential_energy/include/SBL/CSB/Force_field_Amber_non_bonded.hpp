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

#ifndef _SBL_CSB_FORCE_FIELD_AMBER_NON_BONDED_HPP_
#define _SBL_CSB_FORCE_FIELD_AMBER_NON_BONDED_HPP_

/** \file Force_field_Amber_non_bonded.hpp
   \brief The non-bonded terms of the Amber force field (ff14SB, ff19SB): Lennard-Jones and Coulomb, each with its cutoff.
   \author Nelson Feyeux
   \details
   <b>Namespace</b>: SBL::CSB\n
*/

#include <SBL/CSB/Force_field_atomic.hpp>

namespace SBL::CSB {

    /**
       \sbl_add_package_main_class{Molecular_potential_energy, T_Force_field_Amber_non_bonded,

       The non-bonded terms of the Amber force field (ff14SB\, ff19SB): Lennard-Jones and Coulomb\, each with its cutoff.,

       \details Those of T_Force_field_Amber\, without the bonded terms (bonds\, angles\, dihedrals): the energy is
       the sum of the Lennard-Jones and Coulomb terms over the non-bonded pairs (with the exclusions and the 1-4
       scaling of Amber)\, each term over the pairs closer than its own cutoff. It suits structures whose bonded
       terms are constant or left out\, such as rigid bodies moved as a whole. The parameters are read from
       data/force-fields/amber-ff14sb.xml or data/force-fields/amber-ff19sb.xml.

       The cutoffs are distances in angstroms (0: all the pairs).

       \tparam FT_ Floating-point number type (default: double)
       }
    */
    template <class FT_ = double>
    class T_Force_field_Amber_non_bonded : public T_Force_field_atomic<FT_> {
        using Base = T_Force_field_atomic<FT_>;

    public:
        using FT = typename Base::FT;
        using Molecular_potential_energy = T_Molecular_potential_energy<typename Base::LJ_contributions, typename Base::Coulomb_contributions>;
        using Molar_energy_gradient_quantity = typename Molecular_potential_energy::Molar_energy_gradient_quantity;
        using Molar_energy_gradients = typename Molecular_potential_energy::Molar_energy_gradients;
        // Gradient by forward differences, for comparison
        using Molecular_potential_energy_numerical_gradient = T_Molecular_potential_energy_numerical_gradient<Molecular_potential_energy>;

        //! Sets the loader to read the parameters of Amber
        static void set_parameters(typename Base::Potential_energy_parameters_loader &loader) {
            loader.set_parameters_amber();
        }

        //! The energy whose Lennard-Jones and Coulomb terms visit the pairs closer than their cutoffs, in angstroms
        //! (0: all the pairs)
        static Molecular_potential_energy make_energy(const FT &lennard_jones_cutoff, const FT &coulomb_cutoff) {
            return Molecular_potential_energy(Base::make_LJ_contributions(lennard_jones_cutoff), Base::make_Coulomb_contributions(coulomb_cutoff));
        }
    };

} // namespace SBL::CSB

#endif // _SBL_CSB_FORCE_FIELD_AMBER_NON_BONDED_HPP_
