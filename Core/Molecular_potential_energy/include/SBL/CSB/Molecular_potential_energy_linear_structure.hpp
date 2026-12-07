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
// Author(s)     : Frédéric Cazals
//                 Tom Dreyfus
// Contact       : sbl-contact@inria.fr
//
//
#ifndef _SBL_CSB_MOLECULAR_POTENTIAL_ENERGY_LINEAR_STRUCTURE_HPP_
#define _SBL_CSB_MOLECULAR_POTENTIAL_ENERGY_LINEAR_STRUCTURE_HPP_

/**
   \file Molecular_potential_energy_linear_structure.hpp
   \brief Potential energy of a linear covalent structure (BLN): its dihedral term and its bonded contribution.
   \author Frederic Cazals and Tom Dreyfus and Nelson Feyeux
   \details
   <b>Namespace</b>: SBL::CSB\n
*/

#include <SBL/CSB/Molecular_potential_energy.hpp>

#include <cmath>
#include <utility>

namespace SBL::CSB {

    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Molecular_potential_energy_torsion_angle_in_linear_structure_term,

       Defines the term associated to the torsion angle contribution in a linear structure.,

       \details The energy A (1 + cos phi) + B (1 - cos phi) + C (1 + cos 3 phi) + D (1 + cos(phi + pi/4))
       of the dihedral angle phi (signed\, as get_torsion_angle_and_gradient)\, with the coefficients A\,
       B\, C\, D of the secondary structure type of its first particle (get_dihedral_coefficient). This
       is the form of GMIN (keyword BLN)\, whose phi has the sign of the IUPAC convention\, as here and
       in OpenMM; BLN69 has D = 0.

       \tparam ConformationType Type of the input geometric conformation as defined in the package \sbl_ref_package{Molecular_conformation}

       \tparam CovalentStructure Type of the input covalent structure as defined in the package \sbl_ref_package{Molecular_covalent_structure}

       }
    */
    template <class ConformationType, class CovalentStructure>
    class T_Molecular_potential_energy_torsion_angle_in_linear_structure_term : public T_Molecular_potential_energy_term_base<ConformationType, CovalentStructure> {
        using Base = T_Molecular_potential_energy_term_base<ConformationType, CovalentStructure>;

    public:
        //! The name of the term in the decomposition of an energy (T_Molecular_potential_energy::for_each_term)
        static constexpr const char *name = "propers";

        using typename Base::Conformation;
        using typename Base::Covalent_structure;
        using typename Base::FT;
        using typename Base::Torsion_angle_rep;
        using typename Base::Molar_energy_quantity;
        using typename Base::Unit_system_traits;

        //! Adds the energy of the dihedral angle to out, and its gradient if out has gradients.
        template <class Output>
        void operator()(const std::vector<Conformation> &Cs, const std::vector<Covalent_structure> &Ss, const std::pair<unsigned, Torsion_angle_rep> &tuple, Output &out) const {
            const ConformationType &C = Cs[tuple.first];
            const CovalentStructure &S = Ss[tuple.first];
            const Torsion_angle_rep &angle = tuple.second;
            Molar_energy_quantity a = S.get_dihedral_coefficient(S.get_particle_rep(angle, 0), 0);
            Molar_energy_quantity b = S.get_dihedral_coefficient(S.get_particle_rep(angle, 0), 1);
            Molar_energy_quantity c = S.get_dihedral_coefficient(S.get_particle_rep(angle, 0), 2);
            Molar_energy_quantity d = S.get_dihedral_coefficient(S.get_particle_rep(angle, 0), 3);

            // The signed torsion angle: the term D depends on its sign (B30). cos(phi + pi/4) = (cos phi - sin phi) / sqrt(2)
            const auto [phi, derivatives] = get_torsion_angle_and_gradient<WithGradients<Output>>(C, S, angle);
            const FT cosine = std::cos(phi), sine = std::sin(phi);
            Molar_energy_quantity e = (1. + cosine) * a + (1. - cosine) * b + (1. + cosine * (4. * cosine * cosine - 3.)) * c + (1. + (cosine - sine) / std::sqrt(2.)) * d;

            add_energy(out, e);
            if constexpr (WithGradients<Output>) {
                // Derivative of the energy with respect to phi
                Molar_energy_quantity de = -sine * (a - b + (12. * cosine * cosine - 3.) * c) - (sine + cosine) * d / std::sqrt(2.);
                add_particles_gradient(out.gradients[tuple.first], S, get_torsion_angle_particles(S, angle), derivatives, de / Unit_system_traits::angstroms);
            }
        }

    }; // end class T_Molecular_potential_energy_torsion_angle_in_linear_structure_term

    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Molecular_potential_energy_linear_structure_bonded_contribution,

       Contribution of all bonded energy terms to the potential energy function of a linear structure.,

       \details T_Molecular_potential_energy_bonded_contribution with the torsion angle term of a
       linear structure: the bonded lengths\, bonded angles\, torsion angles and improper angles (none
       for BLN)\, in this order.

       \tparam CovalentStructure The type of the input covalent structure\, as defined in the package \sbl_ref_package{Molecular_covalent_structure}.

       }
    */
    template <class ConformationType, class CovalentStructure>
    using T_Molecular_potential_energy_linear_structure_bonded_contribution =
        T_Molecular_potential_energy_bonded_contribution<ConformationType, CovalentStructure,
                                                         T_Molecular_potential_energy_bond_length_term_harmonic<ConformationType, CovalentStructure>,
                                                         T_Molecular_potential_energy_bond_angle_term_harmonic<ConformationType, CovalentStructure>,
                                                         T_Molecular_potential_energy_torsion_angle_in_linear_structure_term<ConformationType, CovalentStructure>>;

} // namespace SBL::CSB

#endif // _SBL_CSB_MOLECULAR_POTENTIAL_ENERGY_LINEAR_STRUCTURE_HPP_
