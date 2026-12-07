// Copyright (c) 2008-2014 Inria Sophia Antipolis - Méditerranée (France).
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

#ifndef _SBL_CSB_FORCE_FIELD_CHARMM_HPP_
#define _SBL_CSB_FORCE_FIELD_CHARMM_HPP_

/** \file Force_field_CHARMM.hpp
   \brief The types of the CHARMM force field (CHARMM36).
   \author Nelson Feyeux
   \details
   <b>Namespace</b>: SBL::CSB\n
*/

#include <SBL/CSB/Force_field_atomic.hpp>

namespace SBL::CSB {

    /**
       \sbl_add_package_main_class{Molecular_potential_energy, T_Force_field_CHARMM,

       The types of the CHARMM force field (CHARMM36).,

       \details Those of T_Force_field_atomic\, the Urey-Bradley term over the bond angles\, and the energy\, sum of the
       bonded\, Urey-Bradley\, Lennard-Jones and Coulomb contributions\, built by make_energy with the thresholds of the
       last two (the default energy visits all the pairs). The parameters are read from data/force-fields/charmm36.xml.

       \tparam FT_ Floating-point number type (default: double)
       }
    */
    template <class FT_ = double>
    class T_Force_field_CHARMM : public T_Force_field_atomic<FT_> {
        using Base = T_Force_field_atomic<FT_>;

    public:
        using Bond_angles_visitor = T_Bond_angles_visitor<typename Base::Covalent_structure>;
        using Urey_Bradley_term = T_Molecular_potential_energy_bond_angle_term_Urey_Bradley<typename Base::Conformation, typename Base::Covalent_structure>;
        using Urey_Bradley_contribution = T_Molecular_potential_energy_contribution<Bond_angles_visitor, Urey_Bradley_term>;

        using FT = typename Base::FT;
        using Molecular_potential_energy = T_Molecular_potential_energy<typename Base::Bonded_contributions, Urey_Bradley_contribution, typename Base::LJ_contributions,
                                                                        typename Base::Coulomb_contributions>;
        using Molar_energy_gradient_quantity = typename Molecular_potential_energy::Molar_energy_gradient_quantity;
        using Molar_energy_gradients = typename Molecular_potential_energy::Molar_energy_gradients;
        // Gradient by forward differences, for comparison
        using Molecular_potential_energy_numerical_gradient = T_Molecular_potential_energy_numerical_gradient<Molecular_potential_energy>;

        //! Sets the loader to read the parameters of CHARMM
        static void set_parameters(typename Base::Potential_energy_parameters_loader &loader) {
            loader.set_parameters_charmm();
        }

        //! The energy whose Lennard-Jones and Coulomb terms visit the pairs closer than their thresholds, in
        //! angstroms (0: all the pairs)
        static Molecular_potential_energy make_energy(const FT &lennard_jones_threshold, const FT &coulomb_threshold) {
            return Molecular_potential_energy(typename Base::Bonded_contributions(), Urey_Bradley_contribution(), Base::make_LJ_contributions(lennard_jones_threshold),
                                              Base::make_Coulomb_contributions(coulomb_threshold));
        }
    };

} // namespace SBL::CSB

#endif // _SBL_CSB_FORCE_FIELD_CHARMM_HPP_
