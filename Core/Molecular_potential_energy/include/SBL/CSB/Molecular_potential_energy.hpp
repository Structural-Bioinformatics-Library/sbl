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
//                 Nelson Feyeux
// Contact       : sbl-contact@inria.fr
//
//
#ifndef _SBL_CSB_MOLECULAR_POTENTIAL_ENERGY_HPP_
#define _SBL_CSB_MOLECULAR_POTENTIAL_ENERGY_HPP_

/**
   \file Molecular_potential_energy.hpp
   \brief Potential energy calculation of a molecular conformation from its covalent structure.
   \author Frederic Cazals and Tom Dreyfus and Nelson Feyeux
   \details
   <b>Namespace</b>: SBL::CSB\n
*/

#include <SBL/CSB/Conformation_traits.hpp>
#include <SBL/CSB/Molecular_potential_energy_terms.hpp>
#include <SBL/CSB/Molecular_potential_energy_visitors.hpp>

#include <cstddef>
#include <tuple>
#include <vector>

namespace SBL::CSB {

    // The visitors are in Molecular_potential_energy_visitors.hpp, the terms in Molecular_potential_energy_terms.hpp

    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Molecular_potential_energy_contribution,

       Contribution of an energy term to the potential energy function.,

       \details It uses the Visitor for visiting all interesting tuples of particles for computing the term given by Term.
       The contribution keeps its visitor\, set at its construction (by default\, a default visitor) and reached by get_visitor.
       With several terms\, the tuples are visited once per term\, the energies of all the terms being accumulated in the same energy.
       \tparam Visitor : model of a class defining the const member function for_each(Cs\, Ss\, term\, out)\, which calls term(Cs\, Ss\, tuple\, out) on all interesting tuples of particles
       \tparam Term model of functor taking a tuple of particles as input and returning their contribution to the energy function for the given term.
       \tparam Terms Other terms using the same visitor.

       }
    */
    template <class Visitor, class Term, typename... Terms>
        requires PotentialEnergyVisitor<Visitor, typename Term::Conformation, typename Term::Covalent_structure>
    class T_Molecular_potential_energy_contribution {
    public:
        using Conformation = typename Term::Conformation;
        using Covalent_structure = typename Term::Covalent_structure;
        using FT = typename Term::FT;
        using Energy_and_gradients = T_Energy_and_gradients<typename Term::Unit_system_traits>;
        using Molar_energy_quantity = typename Energy_and_gradients::Molar_energy_quantity;
        using Molar_energy_gradient_quantity = typename Energy_and_gradients::Molar_energy_gradient_quantity;
        using Molar_energy_gradients = typename Energy_and_gradients::Molar_energy_gradients;
        using Visitor_type = Visitor;

    private:
        Visitor m_visitor;

    public:
        explicit T_Molecular_potential_energy_contribution(const Visitor &visitor = Visitor()) : m_visitor(visitor) {}

        const Visitor &get_visitor() const { return m_visitor; }
        Visitor &get_visitor() { return m_visitor; }

        //! One visit per term, each term adding to out: an energy, or a T_Energy_and_gradients.
        template <class Output>
        void accumulate(const std::vector<Conformation> &Cs, const std::vector<Covalent_structure> &Ss, Output &out) const {
            m_visitor.for_each(Cs, Ss, Term(), out);
            (m_visitor.for_each(Cs, Ss, Terms(), out), ...);
        }

        //! The energy.
        Molar_energy_quantity operator()(const std::vector<Conformation> &Cs, const std::vector<Covalent_structure> &Ss) const {
            Molar_energy_quantity energy = 0;
            accumulate(Cs, Ss, energy);
            return energy;
        }

        //! The energy, and its gradient in gradients (see T_Energy_and_gradients), in the same visits.
        Molar_energy_quantity operator()(const std::vector<Conformation> &Cs, const std::vector<Covalent_structure> &Ss, Molar_energy_gradients &gradients) const {
            set_zero_gradients(Ss, gradients);
            Energy_and_gradients out{0, gradients};
            accumulate(Cs, Ss, out);
            return out.energy;
        }

        //! The energy of each term, in their order: f(name, energy), name being the static member Term::name
        template <class Function>
        void for_each_term(const std::vector<Conformation> &Cs, const std::vector<Covalent_structure> &Ss, Function &&f) const {
            call_with_term_energy<Term>(Cs, Ss, f);
            (call_with_term_energy<Terms>(Cs, Ss, f), ...);
        }

    private:
        template <class OneTerm, class Function>
        void call_with_term_energy(const std::vector<Conformation> &Cs, const std::vector<Covalent_structure> &Ss, Function &f) const {
            Molar_energy_quantity energy = 0;
            m_visitor.for_each(Cs, Ss, OneTerm(), energy);
            f(OneTerm::name, energy);
        }

    }; // end class T_Molecular_potential_energy_contribution

    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Molecular_potential_energy,

       Potential energy function adding up all the input contributions.,

       \details It uses variadic templates for adding up different contributions.
       \tparam Contribution model of a functor taking a conformation and its covalent structure and returning a given energy contribution.
       \tparam Contributions Other contributions.

       }
    */
    template <class Contribution, typename... Contributions>
    class T_Molecular_potential_energy {
    public:
        using Conformation = typename Contribution::Conformation;
        using Covalent_structure = typename Contribution::Covalent_structure;
        using FT = typename Contribution::FT;
        using Energy_and_gradients = typename Contribution::Energy_and_gradients;
        using Molar_energy_quantity = typename Contribution::Molar_energy_quantity;
        using Molar_energy_gradient_quantity = typename Contribution::Molar_energy_gradient_quantity;
        using Molar_energy_gradients = typename Contribution::Molar_energy_gradients;

    private:
        std::tuple<Contribution, Contributions...> m_contributions;

    public:
        //! Default contributions (and visitors)
        T_Molecular_potential_energy() = default;

        //! Given contributions, for instance with set visitors
        explicit T_Molecular_potential_energy(const Contribution &contribution, const Contributions &...contributions)
            : m_contributions(contribution, contributions...) {}

        //! The I-th contribution, in the order of the template parameters
        template <std::size_t I>
        const auto &get_contribution() const { return std::get<I>(m_contributions); }
        template <std::size_t I>
        auto &get_contribution() { return std::get<I>(m_contributions); }

        //! Each contribution in turn, in their order, adding to out: an energy, or a T_Energy_and_gradients.
        template <class Output>
        void accumulate(const std::vector<Conformation> &Cs, const std::vector<Covalent_structure> &Ss, Output &out) const {
            std::apply([&](const auto &...contributions) { (contributions.accumulate(Cs, Ss, out), ...); }, m_contributions);
        }

        //! The energy of each contribution, added in their order (C1 + (C2 + ...))
        Molar_energy_quantity operator()(const std::vector<Conformation> &Cs, const std::vector<Covalent_structure> &Ss) const {
            return std::apply([&](const auto &...contributions) { return (contributions(Cs, Ss) + ...); }, m_contributions);
        }

        //! The energy, and its gradient in gradients (see T_Energy_and_gradients), in one visit per contribution.
        Molar_energy_quantity operator()(const std::vector<Conformation> &Cs, const std::vector<Covalent_structure> &Ss, Molar_energy_gradients &gradients) const {
            set_zero_gradients(Ss, gradients);
            Energy_and_gradients out{0, gradients};
            accumulate(Cs, Ss, out);
            return out.energy;
        }

        //! The energy of each term of each contribution, in their order: f(name, energy), as
        //! T_Molecular_potential_energy_contribution::for_each_term. Their sum is the energy.
        template <class Function>
        void for_each_term(const std::vector<Conformation> &Cs, const std::vector<Covalent_structure> &Ss, Function &&f) const {
            std::apply([&](const auto &...contributions) { (contributions.for_each_term(Cs, Ss, f), ...); }, m_contributions);
        }

    }; // end class T_Molecular_potential_energy

    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Molecular_potential_energy_bonded_contribution,

       Contribution of all bonded energy terms to the potential energy function.,

       \details The potential energy of the five contributions related to bonded lengths\, bonded
       angles\, proper dihedral angles\, improper dihedral angles and CMAP pairs of dihedral angles\, in
       this order: get_contribution<0> to <4> give each of them. The improper angles and the CMAP pairs are
       those the force field creates (T_Molecular_covalent_structure_FF_parameterized_builder): none for a force field without them
       (no CMAP in ff14SB\, for example)\, whose contribution is then 0.

       \tparam ConformationType The type of the input geometric conformation\, as defined in the package \sbl_ref_package{Molecular_conformation}

       \tparam CovalentStructure The type of the input covalent structure\, as defined in the package \sbl_ref_package{Molecular_covalent_structure}

       \tparam EnergyBondedLengthsTerm model of term from bonded lengths.

       \tparam EnergyBondAnglesTerm model of term from bonded angles.

       \tparam EnergyDihedralAnglesTerm model of term from dihedral angles.

       \tparam EnergyImproperAnglesTerm model of term from improper dihedral angles.

       \tparam EnergyCmapTerm model of term from CMAP pairs of dihedral angles.
       }
    */
    template <class ConformationType,
              class CovalentStructure,
              class EnergyBondedLengthsTerm = T_Molecular_potential_energy_bond_length_term_harmonic<ConformationType, CovalentStructure>,
              class EnergyBondAnglesTerm = T_Molecular_potential_energy_bond_angle_term_harmonic<ConformationType, CovalentStructure>,
              class EnergyDihedralAnglesTerm = T_Molecular_potential_energy_torsion_angle_term_periodic<ConformationType, CovalentStructure>,
              class EnergyImproperAnglesTerm = T_Molecular_potential_energy_improper_angle_term<ConformationType, CovalentStructure>,
              class EnergyCmapTerm = T_Molecular_potential_energy_cmap_pair_term<ConformationType, CovalentStructure>>
    using T_Molecular_potential_energy_bonded_contribution = T_Molecular_potential_energy<
        T_Molecular_potential_energy_contribution<T_Bonded_particles_visitor<CovalentStructure>, EnergyBondedLengthsTerm>,
        T_Molecular_potential_energy_contribution<T_Bond_angles_visitor<CovalentStructure>, EnergyBondAnglesTerm>,
        T_Molecular_potential_energy_contribution<T_Dihedral_angles_visitor<CovalentStructure>, EnergyDihedralAnglesTerm>,
        T_Molecular_potential_energy_contribution<T_Improper_angles_visitor<CovalentStructure>, EnergyImproperAnglesTerm>,
        T_Molecular_potential_energy_contribution<T_Cmap_pairs_visitor<CovalentStructure>, EnergyCmapTerm>>;

    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Molecular_potential_energy_numerical_gradient,

       Computes numerically the gradient of a potential energy function.,

       \details Given an epsilon value eps\, it computes the value
       (f(x+eps)- f(x))/eps for each coordinate x\, providing a naive
       numerical approximation of the gradient of f.
       }
    */
    template <class MolecularPotentialEnergy>
    class T_Molecular_potential_energy_numerical_gradient {
    public:
        using Conformation = typename MolecularPotentialEnergy::Conformation;
        using FT = typename MolecularPotentialEnergy::FT;
        using Covalent_structure = typename MolecularPotentialEnergy::Covalent_structure;
        using Unit_system_traits = typename Covalent_structure::Unit_system_traits;
        using Molar_energy_quantity = typename Unit_system_traits::Molar_energy_quantity;
        using Molar_energy_gradient_quantity = typename Unit_system_traits::Molar_energy_gradient_quantity;
        using Molar_energy_gradients = std::vector<std::vector<Molar_energy_gradient_quantity>>;

    private:
        MolecularPotentialEnergy m_energy;

    public:
        //! The gradient of the given energy (by default, a default energy)
        explicit T_Molecular_potential_energy_numerical_gradient(const MolecularPotentialEnergy &energy = MolecularPotentialEnergy()) : m_energy(energy) {}

        void operator()(const std::vector<Conformation> &Cs, const std::vector<Covalent_structure> &Ss, Molar_energy_gradients &gradients, const FT &epsilon = 0.00001) const {
            const auto e = m_energy(Cs, Ss);
            std::vector<Conformation> Cxs(Cs);
            gradients.resize(Cs.size());
            for (std::size_t k = 0; k < Cs.size(); k++) {
                Conformation &Cx = Cxs[k];
                std::size_t dim = T_Conformation_traits<Conformation>::dimension(Cx);
                gradients[k].assign(dim, 0. * Molar_energy_gradient_quantity());
                for (std::size_t i = 0; i < dim; i++) {
                    T_Conformation_traits<Conformation>::at(Cx, i) += epsilon;
                    gradients[k][i] = (m_energy(Cxs, Ss) - e) / epsilon / Unit_system_traits::angstroms;
                    T_Conformation_traits<Conformation>::at(Cx, i) -= epsilon;
                }
            }
        }

    }; // end class T_Molecular_potential_energy_numerical_gradient

} // end namespace SBL::CSB

#endif // _SBL_CSB_MOLECULAR_POTENTIAL_ENERGY_HPP_
