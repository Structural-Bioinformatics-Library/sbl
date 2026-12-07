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

#ifndef _SBL_CSB_FORCE_FIELD_BLN_HPP_
#define _SBL_CSB_FORCE_FIELD_BLN_HPP_

/** \file Force_field_BLN.hpp
   \brief The types of the BLN force field, a coarse-grained model of BLN69.
   \author Nelson Feyeux
   \details
   <b>Namespace</b>: SBL::CSB\n
*/

#include <string>
#include <vector>

#include <SBL/CSB/Molecular_covalent_structure.hpp>
#include <SBL/CSB/Particle_info_string.hpp>
#include <SBL/CSB/Covalent_structure_builder_for_BLN69.hpp>

#include <SBL/CSB/Conformation_traits_vector.hpp>
#include <SBL/IO/Conformation_loader.h>

#include <SBL/Models/Unit_system_traits_AKMA.hpp>
#include <SBL/Models/Unit_system_traits_for_potential_energy.hpp>

#include <SBL/CSB/Molecular_potential_energy.hpp>
#include <SBL/CSB/Molecular_potential_energy_linear_structure.hpp>
#include <SBL/IO/Potential_energy_parameters_loader.hpp>
#include <SBL/CSB/Molecular_covalent_structure_FF_parameterized_builder.hpp>

namespace SBL::CSB {

    /**
       \sbl_add_package_main_class{Molecular_potential_energy, T_Force_field_BLN,

       The types of the BLN69 force field.,

       \details Covalent structure of BLN69 built by T_Covalent_structure_builder_for_BLN69 (69 beads)\, conformations as
       vectors of Cartesian coordinates\, parameters read from data/force-fields/bln69.xml\, bonded terms of the linear structure
       (bonds\, angles\, dihedrals) and Lennard-Jones term over all the non-bonded pairs.

       \tparam FT_ Floating-point number type (default: double)
       }
    */
    template <class FT_ = double>
    class T_Force_field_BLN {
    public:
        using FT = FT_;

        // Covalent structure, as built
        using Covalent_structure_base = T_Molecular_covalent_structure<std::string>;
        using Covalent_structure_builder = T_Covalent_structure_builder_for_BLN69<Covalent_structure_base>;

        // Conformations
        using Conformation = std::vector<FT>;
        using Conformation_traits = T_Conformation_traits<Conformation>;
        using Conformation_builder = T_Conformation_builder_cartesian_default<Conformation>;
        using Conformations_loader = SBL::IO::T_Conformation_loader<Conformation_builder>;

        // Units
        using Unit_system_traits = SBL::Models::T_Unit_system_traits_for_potential_energy<SBL::Models::T_Unit_system_traits_AKMA<FT>>;
        using Molar_energy = typename Unit_system_traits::Molar_energy_quantity;

        // Parameters: the loader reads the XML file. The covalent structure the energy works on, with its parameters,
        // is built from the built structure and the loader: Covalent_structure(S_base, parameters_loader)
        using Potential_energy_parameters_loader = SBL::IO::T_Potential_energy_parameters_loader<Covalent_structure_base, Unit_system_traits, FT>;
        using Build_structure_parameters = T_Molecular_covalent_structure_FF_parameterized_builder<Covalent_structure_base, Potential_energy_parameters_loader>;
        using Covalent_structure = typename Build_structure_parameters::Covalent_structure;

        // Contributions and energy
        using Bonded_contributions = T_Molecular_potential_energy_linear_structure_bonded_contribution<Conformation, Covalent_structure>;
        using Non_bonded_visitor = T_Unbonded_particles_visitor<Covalent_structure>;
        using Lennard_Jones_term = T_Molecular_potential_energy_Lennard_Jones_term<Conformation, Covalent_structure>;
        using Non_bonded_contributions = T_Molecular_potential_energy_contribution<Non_bonded_visitor, Lennard_Jones_term>;
        using Molecular_potential_energy = T_Molecular_potential_energy<Bonded_contributions, Non_bonded_contributions>;
        using Molar_energy_gradient_quantity = typename Molecular_potential_energy::Molar_energy_gradient_quantity;
        using Molar_energy_gradients = typename Molecular_potential_energy::Molar_energy_gradients;
        // Gradient by forward differences, for comparison
        using Molecular_potential_energy_numerical_gradient = T_Molecular_potential_energy_numerical_gradient<Molecular_potential_energy>;

        //! Sets the loader to read the parameters of BLN
        static void set_parameters(Potential_energy_parameters_loader &loader) {
            loader.set_parameters_BLN();
        }
    };

} // namespace SBL::CSB

#endif // _SBL_CSB_FORCE_FIELD_BLN_HPP_
