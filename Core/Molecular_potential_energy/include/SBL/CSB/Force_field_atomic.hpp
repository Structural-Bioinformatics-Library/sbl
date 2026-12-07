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

#ifndef _SBL_CSB_FORCE_FIELD_ATOMIC_HPP_
#define _SBL_CSB_FORCE_FIELD_ATOMIC_HPP_

/** \file Force_field_atomic.hpp
   \brief The types common to the all-atom force fields of proteins, Amber and CHARMM.
   \author Nelson Feyeux
   \details
   <b>Namespace</b>: SBL::CSB\n
*/

#include <vector>

#include <SBL/IO/Molecular_covalent_structure_loader.hpp>
#include <SBL/CSB/Molecular_covalent_structure_instantiations.hpp>

#include <SBL/CSB/Conformation_traits_vector.hpp>
#include <SBL/IO/Conformation_loader.h>

#include <SBL/Models/Unit_system_traits_AKMA.hpp>
#include <SBL/Models/Unit_system_traits_for_potential_energy.hpp>

#include <SBL/CSB/Molecular_potential_energy.hpp>
#include <SBL/IO/Potential_energy_parameters_loader.hpp>
#include <SBL/CSB/Molecular_covalent_structure_FF_parameterized_builder.hpp>

namespace SBL::CSB {

    /**
       \sbl_add_package_main_class{Molecular_potential_energy, T_Force_field_atomic,

       The types common to the all-atom force fields of proteins (T_Force_field_Amber\, T_Force_field_CHARMM).,

       \details Covalent structure loaded from a PDB file with its hydrogens\, conformations as vectors of Cartesian
       coordinates\, AKMA units\, parameters read from an OpenMM XML file\, bonded terms (bonds\, angles\, proper and
       improper dihedrals\, CMAP)\, Lennard-Jones and Coulomb contributions over the non-bonded pairs\, each with its
       own visitor\, hence its own distance threshold (all the pairs with the default visitor): a short threshold
       suits the Lennard-Jones term\, not the Coulomb term.

       \tparam FT_ Floating-point number type (default: double)
       }
    */
    template <class FT_ = double>
    class T_Force_field_atomic {
    public:
        using FT = FT_;

        // Covalent structure, as loaded from the PDB file
        using Covalent_structure_base = MCS_HIT;
        using Covalent_structure_loader = MCS_loader_biomols_HIT;

        // Conformations
        using Conformation = std::vector<FT>;
        using Conformation_traits = T_Conformation_traits<Conformation>;
        using Conformation_builder = T_Conformation_builder_cartesian_default<Conformation>;
        using Conformations_loader = SBL::IO::T_Conformation_loader<Conformation_builder>;

        // Units
        using Unit_system_traits = SBL::Models::T_Unit_system_traits_for_potential_energy<SBL::Models::T_Unit_system_traits_AKMA<FT>>;
        using Molar_energy = typename Unit_system_traits::Molar_energy_quantity;

        // Parameters: the loader reads the XML file. The covalent structure the energy works on, with its parameters,
        // is built from the loaded structure and the loader: Covalent_structure(S_base, parameters_loader)
        using Potential_energy_parameters_loader = SBL::IO::T_Potential_energy_parameters_loader<Covalent_structure_base, Unit_system_traits, FT>;
        using Build_structure_parameters = T_Molecular_covalent_structure_FF_parameterized_builder<Covalent_structure_base, Potential_energy_parameters_loader>;
        using Covalent_structure = typename Build_structure_parameters::Covalent_structure;

        // Contributions
        using Bonded_contributions = T_Molecular_potential_energy_bonded_contribution<Conformation, Covalent_structure>;
        using Non_bonded_visitor = T_Unbonded_particles_with_threshold_visitor<Covalent_structure, Conformation>;
        using Lennard_Jones_term = T_Molecular_potential_energy_Lennard_Jones_term<Conformation, Covalent_structure>;
        using Electrostatic_term = T_Molecular_potential_energy_electrostatic_term<Conformation, Covalent_structure>;
        // The Lennard-Jones and Coulomb terms: one contribution each, so that each has its own visitor (threshold)
        using LJ_contributions = T_Molecular_potential_energy_contribution<Non_bonded_visitor, Lennard_Jones_term>;
        using Coulomb_contributions = T_Molecular_potential_energy_contribution<Non_bonded_visitor, Electrostatic_term>;

    protected:
        // The non-bonded contributions with their thresholds, in angstroms (0: all the pairs)
        static LJ_contributions make_LJ_contributions(const FT &lennard_jones_threshold) {
            return LJ_contributions(Non_bonded_visitor(lennard_jones_threshold));
        }
        static Coulomb_contributions make_Coulomb_contributions(const FT &coulomb_threshold) {
            return Coulomb_contributions(Non_bonded_visitor(coulomb_threshold));
        }
    };

} // namespace SBL::CSB

#endif // _SBL_CSB_FORCE_FIELD_ATOMIC_HPP_
