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
#pragma once

/** \file Biomolecular_complex.hpp
    \brief A biomolecular complex: the molecules of one or several structure files, each with its covalent structure, its
    conformations and its protein and nucleic acid representations, and its potential energy.
    \author Nelson Feyeux
    \details
    <b>Namespace</b>: SBL::CSB\n
*/

#include <algorithm>
#include <functional>
#include <iostream>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include <SBL/CSB/Molecular_covalent_structure.hpp>
#include <SBL/CSB/Molecular_potential_energy.hpp>

namespace SBL::CSB {

    //! The data of the potential energy of a complex: one parameterized covalent structure per molecule, the distance
    //! thresholds of the non-bonded pairs (Lennard-Jones, Coulomb) and the energy using them. Nothing without force field.
    template <class ForceField>
    struct T_Biomolecular_complex_energy_data {
        typedef typename ForceField::Covalent_structure Molecular_covalent_structure_FF_parameterized;
        typedef typename ForceField::Molecular_potential_energy Molecular_potential_energy;
        typedef typename ForceField::Non_bonded_visitor Non_bonded_visitor;
        typedef typename Non_bonded_visitor::FT FT;
        typedef typename Molecular_potential_energy::Molar_energy_gradients Molar_energy_gradients;
        typedef typename ForceField::Unit_system_traits Unit_system_traits;
        //! The non-bonded terms between the molecules: the pairs of particles of distinct structures only, a
        //! visitor per term (its threshold)
        typedef T_Unbonded_particles_with_threshold_visitor<typename ForceField::Covalent_structure, typename ForceField::Conformation, false> Inter_molecular_visitor;
        typedef T_Molecular_potential_energy_contribution<Inter_molecular_visitor, typename ForceField::Lennard_Jones_term> Inter_molecular_LJ_contribution;
        typedef T_Molecular_potential_energy_contribution<Inter_molecular_visitor, typename ForceField::Electrostatic_term> Inter_molecular_coulomb_contribution;
        typedef T_Molecular_potential_energy<Inter_molecular_LJ_contribution, Inter_molecular_coulomb_contribution> Inter_molecular_energy;

        //! The default distance thresholds of the Lennard-Jones and Coulomb pairs, in angstroms
        static constexpr double default_lennard_jones_threshold = 10.;
        static constexpr double default_coulomb_threshold = 10.;

        //! The energy of the force field with the thresholds of its Lennard-Jones and Coulomb terms (0: all the pairs)
        static Molecular_potential_energy make_energy(const FT &lennard_jones_threshold, const FT &coulomb_threshold) {
            return ForceField::make_energy(lennard_jones_threshold, coulomb_threshold);
        }

        std::vector<Molecular_covalent_structure_FF_parameterized> m_covalent_structures_FF_parameterized;
        FT m_lennard_jones_threshold = default_lennard_jones_threshold;
        FT m_coulomb_threshold = default_coulomb_threshold;
        Molecular_potential_energy m_energy = make_energy(m_lennard_jones_threshold, m_coulomb_threshold);
    };

    template <>
    struct T_Biomolecular_complex_energy_data<void> {};

    /**
       \sbl_add_package_main_class{Biomolecular_complex, T_Biomolecular_complex,
       The molecules of one or several structure files\, with their covalent structures\, conformations\, representations and potential energy,
       \tparam ProteinRepresentation A model of SBL::CSB::T_Protein_representation
       \tparam NucleicAcidRepresentation A model of SBL::CSB::T_Nucleic_acid_representation
       \tparam ForceField A force field of the package \sbl_ref_package{Molecular_potential_energy} (e.g. T_Force_field_Amber)\, or void (default) for no energy
       }

       \details A molecule is a group of chains linked by covalent bonds (e.g. two chains linked by a disulfide
       bond): a chain is never split, even if residues are missing. Each molecule has its own covalent structure,
       whose embedded particles are numbered 0 ... n-1, in the order of their positions in the structure of the
       file. The conformation of the complex is a vector of conformations, one per molecule, in the order of
       get_molecules(): it is the vector of conformations of the potential energy. It is that of the first model
       of each file (a warning is printed for a file with several models). The energies are in kcal/mol, and
       their gradients are one vector per molecule, in kcal/mol/A, with the 3 derivatives of each particle in the
       order of its conformation.

       A complex may gather several files (e.g. a receptor and a ligand, for docking): the molecules of the first
       file, then those of the second... Molecules of distinct files are never bonded, and may have the same chain
       identifiers.
    */
    template <class ProteinRepresentation, class NucleicAcidRepresentation, class ForceField = void>
    class T_Biomolecular_complex : private T_Biomolecular_complex_energy_data<ForceField> {
    public:
        typedef ProteinRepresentation Protein_representation;
        typedef NucleicAcidRepresentation Nucleic_acid_representation;
        typedef ForceField Force_field;
        typedef typename Protein_representation::Molecular_covalent_structure Molecular_covalent_structure;
        typedef typename Protein_representation::Conformation_type Conformation;
        typedef typename Protein_representation::Molecular_system Molecular_system;
        typedef typename Molecular_covalent_structure::Particle_rep Particle_rep;
        typedef typename Molecular_covalent_structure::Particle_info Particle_info;

        //! The gradients of an energy: one vector per molecule, as a conformation of the complex
        typedef std::vector<std::vector<double>> Gradients;

        //! The energy of each term of the force field (bonds, angles, ..., lennard_jones, coulomb), in kcal/mol: pairs
        //! (name, energy) in the order of the force field, the names being those of the terms (static member name)
        typedef std::vector<std::pair<std::string, double>> Energy_terms;

        static constexpr bool has_force_field = !std::is_void_v<ForceField>;

        //! A molecule: chains linked by covalent bonds
        class Molecule {
            friend class T_Biomolecular_complex;

        public:
            // Its representations refer to the covalent structures of its chains: a molecule is moved, not copied
            Molecule() = default;
            Molecule(const Molecule &) = delete;
            Molecule &operator=(const Molecule &) = delete;
            Molecule(Molecule &&) = default;
            Molecule &operator=(Molecule &&) = default;

            //! The index of its file, in get_molecular_systems()
            std::size_t get_file() const { return m_file; }
            //! The identifiers of its chains, in increasing order
            const std::vector<char> &get_chains() const { return m_chains; }
            //! Its covalent structure (positions 0 ... n-1), with the bonds between its chains
            const Molecular_covalent_structure &get_covalent_structure() const { return m_covalent_structure; }
            //! The position in the covalent structure of the file of its embedded particle i
            const std::vector<int> &get_file_positions() const { return m_file_positions; }
            //! Its protein representation (0 or 1), with its polypeptide chains
            const std::vector<std::unique_ptr<Protein_representation>> &get_proteins() const { return m_proteins; }
            //! Its nucleic acid representation (0 or 1), with its polynucleotide chains
            const std::vector<std::unique_ptr<Nucleic_acid_representation>> &get_nucleic_acids() const { return m_nucleic_acids; }

        private:
            std::size_t m_file = 0;
            std::vector<char> m_chains;
            Molecular_covalent_structure m_covalent_structure;
            std::vector<int> m_file_positions;
            // The representations keep references to the covalent structures of their chains: these stay in place
            std::vector<std::unique_ptr<Molecular_covalent_structure>> m_chain_covalent_structures;
            std::vector<std::unique_ptr<Protein_representation>> m_proteins;
            std::vector<std::unique_ptr<Nucleic_acid_representation>> m_nucleic_acids;
        };

    public:
        //! \name Construction
        //! @{

        //! The complex of the molecular system, whose covalent structure (with its linear positions) is file_structure.
        //! Its conformation and its representations are those of the first model.
        T_Biomolecular_complex(const std::string &name, std::shared_ptr<Molecular_system> molecular_system, const Molecular_covalent_structure &file_structure);

        //! The complex of several files: the molecular system of each file, and its covalent structure.
        T_Biomolecular_complex(const std::string &name, const std::vector<std::shared_ptr<Molecular_system>> &molecular_systems,
                               const std::vector<std::reference_wrapper<const Molecular_covalent_structure>> &file_structures);

        //! The complex of one file, whose molecules are given by groups of chains (e.g. {"AB", "C"}): the chains of a
        //! group form one molecule, even if no covalent bond links them (e.g. the two variable domains of an
        //! antibody), and with the chains linked to them by covalent bonds. The chains of no group form the molecules
        //! of the covalent bonds. Two groups may not share chains linked by covalent bonds.
        T_Biomolecular_complex(const std::string &name, std::shared_ptr<Molecular_system> molecular_system, const Molecular_covalent_structure &file_structure,
                               const std::vector<std::string> &molecules);

        // The representations refer to the molecules and to the molecular system: the complex is moved, not copied
        T_Biomolecular_complex(const T_Biomolecular_complex &) = delete;
        T_Biomolecular_complex &operator=(const T_Biomolecular_complex &) = delete;
        T_Biomolecular_complex(T_Biomolecular_complex &&) = default;
        T_Biomolecular_complex &operator=(T_Biomolecular_complex &&) = default;

        //! @}
        //! \name Access
        //! @{

        const std::string &get_name() const { return m_name; }
        //! The molecular systems of the files
        const std::vector<std::shared_ptr<Molecular_system>> &get_molecular_systems() const { return m_molecular_systems; }
        const Molecular_system &get_molecular_system(std::size_t f = 0) const { return *m_molecular_systems.at(f); }
        const std::vector<Molecule> &get_molecules() const { return m_molecules; }
        //! The conformation of the complex: one conformation per molecule
        const std::vector<Conformation> &get_conformation() const { return m_conformation; }
        //! The index of the molecule of the chain c of the file f
        std::size_t get_molecule(char c, std::size_t f = 0) const {
            for (std::size_t i = 0; i < m_molecules.size(); i++)
                if (m_molecules[i].m_file == f && std::find(m_molecules[i].m_chains.begin(), m_molecules[i].m_chains.end(), c) != m_molecules[i].m_chains.end())
                    return i;
            throw std::runtime_error(m_name + ": no chain " + std::string(1, c) + " in the file " + std::to_string(f));
        }

        //! @}
        //! \name Potential energy (with a force field)
        //! @{

        //! Builds one parameterized covalent structure per molecule, once: parameters_loader is the loaded force field
        template <class ParametersLoader, class FF = ForceField>
            requires(!std::is_void_v<FF>)
        void build_covalent_structures_FF_parameterized(const ParametersLoader &parameters_loader) {
            this->m_covalent_structures_FF_parameterized.clear();
            for (const Molecule &molecule : m_molecules)
                this->m_covalent_structures_FF_parameterized.emplace_back(molecule.m_covalent_structure, parameters_loader);
        }

        //! The parameterized covalent structures, one per molecule
        template <class FF = ForceField>
            requires(!std::is_void_v<FF>)
        const auto &get_covalent_structures_FF_parameterized() const {
            return this->m_covalent_structures_FF_parameterized;
        }

        //! The distance threshold of the Lennard-Jones and Coulomb pairs, in angstroms (0: all the pairs), for all
        //! the energies: set_non_bonded_thresholds(threshold, threshold).
        template <class FT, class FF = ForceField>
            requires(!std::is_void_v<FF>)
        void set_non_bonded_threshold(const FT &threshold) {
            this->set_non_bonded_thresholds(threshold, threshold);
        }

        //! The distance thresholds of the Lennard-Jones and Coulomb pairs, in angstroms (0: all the pairs), for all
        //! the energies. By default, 10 and 10 (default_lennard_jones_threshold, default_coulomb_threshold): a short
        //! threshold suits the Lennard-Jones term, a longer one the Coulomb term.
        template <class FT, class FF = ForceField>
            requires(!std::is_void_v<FF>)
        void set_non_bonded_thresholds(const FT &lennard_jones_threshold, const FT &coulomb_threshold) {
            this->m_energy = T_Biomolecular_complex_energy_data<FF>::make_energy(lennard_jones_threshold, coulomb_threshold);
            this->m_lennard_jones_threshold = lennard_jones_threshold;
            this->m_coulomb_threshold = coulomb_threshold;
        }

        //! The threshold of the non-bonded pairs: that of the Lennard-Jones pairs, if the two differ
        template <class FF = ForceField>
            requires(!std::is_void_v<FF>)
        auto get_non_bonded_threshold() const {
            return this->m_lennard_jones_threshold;
        }

        template <class FF = ForceField>
            requires(!std::is_void_v<FF>)
        auto get_lennard_jones_threshold() const {
            return this->m_lennard_jones_threshold;
        }

        template <class FF = ForceField>
            requires(!std::is_void_v<FF>)
        auto get_coulomb_threshold() const {
            return this->m_coulomb_threshold;
        }

        //! The energy of the conformations, one per molecule
        template <class FF = ForceField>
            requires(!std::is_void_v<FF>)
        double energy(const std::vector<Conformation> &conformations) const {
            check_energy(conformations);
            return T_Biomolecular_complex_energy_data<FF>::Unit_system_traits::value(this->m_energy(conformations, this->m_covalent_structures_FF_parameterized));
        }

        //! The energy of the conformations, and its gradients
        template <class FF = ForceField>
            requires(!std::is_void_v<FF>)
        double energy(const std::vector<Conformation> &conformations, Gradients &gradients) const {
            check_energy(conformations);
            typename T_Biomolecular_complex_energy_data<FF>::Molar_energy_gradients G;
            const auto e = this->m_energy(conformations, this->m_covalent_structures_FF_parameterized, G);
            set_zero_gradients(conformations, gradients);
            for (std::size_t i = 0; i < G.size(); i++)
                copy_gradient<FF>(G[i], gradients[i]);
            return T_Biomolecular_complex_energy_data<FF>::Unit_system_traits::value(e);
        }

        //! The energy of the conformation of the complex
        template <class FF = ForceField>
            requires(!std::is_void_v<FF>)
        double energy() const {
            return this->energy(m_conformation);
        }

        //! The energy of each term, in the conformations: their sum is energy(conformations)
        template <class FF = ForceField>
            requires(!std::is_void_v<FF>)
        Energy_terms energy_terms(const std::vector<Conformation> &conformations) const {
            check_energy(conformations);
            return get_energy_terms<FF>(this->m_energy, conformations, this->m_covalent_structures_FF_parameterized);
        }

        //! The same, in the conformation of the complex
        template <class FF = ForceField>
            requires(!std::is_void_v<FF>)
        Energy_terms energy_terms() const {
            return this->energy_terms(m_conformation);
        }

        //! The energy of the molecule i alone, in its conformation conformations[i]: its bonded terms and the
        //! non-bonded terms of its pairs of particles. The total energy is the sum of the energies of the molecules
        //! and of the energies between two molecules.
        template <class FF = ForceField>
            requires(!std::is_void_v<FF>)
        double intra_molecular_energy(std::size_t i, const std::vector<Conformation> &conformations) const {
            check_energy(conformations);
            // The energy takes vectors: copies of the conformation and of the parameterized covalent structure
            const std::vector<Conformation> C(1, conformations.at(i));
            const std::vector<typename T_Biomolecular_complex_energy_data<FF>::Molecular_covalent_structure_FF_parameterized> S(1, this->m_covalent_structures_FF_parameterized.at(i));
            return T_Biomolecular_complex_energy_data<FF>::Unit_system_traits::value(this->m_energy(C, S));
        }

        //! The same, and its gradients: those of the molecule i, 0 for the other molecules
        template <class FF = ForceField>
            requires(!std::is_void_v<FF>)
        double intra_molecular_energy(std::size_t i, const std::vector<Conformation> &conformations, Gradients &gradients) const {
            check_energy(conformations);
            const std::vector<Conformation> C(1, conformations.at(i));
            const std::vector<typename T_Biomolecular_complex_energy_data<FF>::Molecular_covalent_structure_FF_parameterized> S(1, this->m_covalent_structures_FF_parameterized.at(i));
            typename T_Biomolecular_complex_energy_data<FF>::Molar_energy_gradients G;
            const auto e = this->m_energy(C, S, G);
            set_zero_gradients(conformations, gradients);
            copy_gradient<FF>(G[0], gradients[i]);
            return T_Biomolecular_complex_energy_data<FF>::Unit_system_traits::value(e);
        }

        //! The same, in the conformation of the complex
        template <class FF = ForceField>
            requires(!std::is_void_v<FF>)
        double intra_molecular_energy(std::size_t i) const {
            return this->intra_molecular_energy(i, m_conformation);
        }

        //! The energy of each term of the molecule i alone: their sum is intra_molecular_energy(i, conformations)
        template <class FF = ForceField>
            requires(!std::is_void_v<FF>)
        Energy_terms intra_molecular_energy_terms(std::size_t i, const std::vector<Conformation> &conformations) const {
            check_energy(conformations);
            const std::vector<Conformation> C(1, conformations.at(i));
            const std::vector<typename T_Biomolecular_complex_energy_data<FF>::Molecular_covalent_structure_FF_parameterized> S(1, this->m_covalent_structures_FF_parameterized.at(i));
            return get_energy_terms<FF>(this->m_energy, C, S);
        }

        //! The same, in the conformation of the complex
        template <class FF = ForceField>
            requires(!std::is_void_v<FF>)
        Energy_terms intra_molecular_energy_terms(std::size_t i) const {
            return this->intra_molecular_energy_terms(i, m_conformation);
        }

        //! The energy between the molecules i and j (i != j): the non-bonded terms of the pairs of particles of i and j
        template <class FF = ForceField>
            requires(!std::is_void_v<FF>)
        double inter_molecular_energy(std::size_t i, std::size_t j, const std::vector<Conformation> &conformations) const {
            typename T_Biomolecular_complex_energy_data<FF>::Molar_energy_gradients *no_gradients = nullptr;
            return inter_molecular_energy_and_gradients<FF>(i, j, conformations, no_gradients);
        }

        //! The same, and its gradients: those of the molecules i and j, 0 for the other molecules
        template <class FF = ForceField>
            requires(!std::is_void_v<FF>)
        double inter_molecular_energy(std::size_t i, std::size_t j, const std::vector<Conformation> &conformations, Gradients &gradients) const {
            typename T_Biomolecular_complex_energy_data<FF>::Molar_energy_gradients G;
            const double e = inter_molecular_energy_and_gradients<FF>(i, j, conformations, &G);
            set_zero_gradients(conformations, gradients);
            copy_gradient<FF>(G[0], gradients[i]);
            copy_gradient<FF>(G[1], gradients[j]);
            return e;
        }

        //! The same, in the conformation of the complex
        template <class FF = ForceField>
            requires(!std::is_void_v<FF>)
        double inter_molecular_energy(std::size_t i, std::size_t j) const {
            return this->inter_molecular_energy(i, j, m_conformation);
        }

        //! The energy of each term between the molecules i and j (lennard_jones, coulomb): their sum is
        //! inter_molecular_energy(i, j, conformations)
        template <class FF = ForceField>
            requires(!std::is_void_v<FF>)
        Energy_terms inter_molecular_energy_terms(std::size_t i, std::size_t j, const std::vector<Conformation> &conformations) const {
            check_energy(conformations);
            if (i == j)
                throw std::runtime_error("T_Biomolecular_complex::inter_molecular_energy_terms: the same molecule " + std::to_string(i) + " twice");
            const std::vector<Conformation> C = {conformations.at(i), conformations.at(j)};
            const std::vector<typename T_Biomolecular_complex_energy_data<FF>::Molecular_covalent_structure_FF_parameterized> S = {this->m_covalent_structures_FF_parameterized.at(i), this->m_covalent_structures_FF_parameterized.at(j)};
            return get_energy_terms<FF>(make_inter_molecular_energy<FF>(), C, S);
        }

        //! The same, in the conformation of the complex
        template <class FF = ForceField>
            requires(!std::is_void_v<FF>)
        Energy_terms inter_molecular_energy_terms(std::size_t i, std::size_t j) const {
            return this->inter_molecular_energy_terms(i, j, m_conformation);
        }

        //! The energy of a selection of molecules, as if they were alone: the energies of the selected molecules and
        //! the energies between two of them. With all the molecules, it is energy().
        template <class FF = ForceField>
            requires(!std::is_void_v<FF>)
        double molecules_energy(const std::vector<std::size_t> &molecules, const std::vector<Conformation> &conformations) const {
            Gradients *no_gradients = nullptr;
            return molecules_energy_and_gradients<FF>(molecules, conformations, no_gradients);
        }

        //! The same, and its gradients: those of the selected molecules, 0 for the other molecules
        template <class FF = ForceField>
            requires(!std::is_void_v<FF>)
        double molecules_energy(const std::vector<std::size_t> &molecules, const std::vector<Conformation> &conformations, Gradients &gradients) const {
            return molecules_energy_and_gradients<FF>(molecules, conformations, &gradients);
        }

        //! The same, in the conformation of the complex
        template <class FF = ForceField>
            requires(!std::is_void_v<FF>)
        double molecules_energy(const std::vector<std::size_t> &molecules) const {
            return this->molecules_energy(molecules, m_conformation);
        }

        //! @}

    private:
        void build_molecules(std::size_t f, const Molecular_covalent_structure &file_structure, const std::vector<std::string> &molecules = {});
        void build_conformations();
        void build_representations();

        // The energy of the selected molecules, and its gradients if G is not null
        template <class FF>
        double molecules_energy_and_gradients(const std::vector<std::size_t> &molecules, const std::vector<Conformation> &conformations, Gradients *G) const {
            check_energy(conformations);
            for (std::size_t a = 0; a < molecules.size(); a++) {
                if (molecules[a] >= m_molecules.size())
                    throw std::runtime_error(m_name + ": no molecule " + std::to_string(molecules[a]));
                for (std::size_t b = 0; b < a; b++)
                    if (molecules[a] == molecules[b])
                        throw std::runtime_error(m_name + ": the molecule " + std::to_string(molecules[a]) + " is selected twice");
            }
            if (G != nullptr)
                set_zero_gradients(conformations, *G);
            Gradients g;
            auto add = [&](double e) {
                if (G != nullptr)
                    for (std::size_t m = 0; m < g.size(); m++)
                        for (std::size_t p = 0; p < g[m].size(); p++)
                            (*G)[m][p] += g[m][p];
                return e;
            };
            double e = 0;
            for (std::size_t a = 0; a < molecules.size(); a++) {
                e += G == nullptr ? this->intra_molecular_energy(molecules[a], conformations) : add(this->intra_molecular_energy(molecules[a], conformations, g));
                for (std::size_t b = 0; b < a; b++)
                    e += G == nullptr ? this->inter_molecular_energy(molecules[b], molecules[a], conformations)
                                      : add(this->inter_molecular_energy(molecules[b], molecules[a], conformations, g));
            }
            return e;
        }

        // The energy between the molecules i and j, and its gradients (one per molecule: i, j) if G is not null
        template <class FF>
        double inter_molecular_energy_and_gradients(std::size_t i, std::size_t j, const std::vector<Conformation> &conformations,
                                                    typename T_Biomolecular_complex_energy_data<FF>::Molar_energy_gradients *G) const {
            check_energy(conformations);
            if (i == j)
                throw std::runtime_error("T_Biomolecular_complex::inter_molecular_energy: the same molecule " + std::to_string(i) + " twice");
            typedef T_Biomolecular_complex_energy_data<FF> Energy_data;
            // The energy takes vectors: copies of the conformations and of the parameterized covalent structures
            const std::vector<Conformation> C = {conformations.at(i), conformations.at(j)};
            const std::vector<typename Energy_data::Molecular_covalent_structure_FF_parameterized> S = {this->m_covalent_structures_FF_parameterized.at(i), this->m_covalent_structures_FF_parameterized.at(j)};
            const typename Energy_data::Inter_molecular_energy inter = make_inter_molecular_energy<FF>();
            return Energy_data::Unit_system_traits::value(G == nullptr ? inter(C, S) : inter(C, S, *G));
        }

        // The non-bonded terms between two molecules, with the thresholds of the complex
        template <class FF>
        typename T_Biomolecular_complex_energy_data<FF>::Inter_molecular_energy make_inter_molecular_energy() const {
            typedef T_Biomolecular_complex_energy_data<FF> Energy_data;
            return typename Energy_data::Inter_molecular_energy(
                typename Energy_data::Inter_molecular_LJ_contribution(typename Energy_data::Inter_molecular_visitor(this->m_lennard_jones_threshold)),
                typename Energy_data::Inter_molecular_coulomb_contribution(typename Energy_data::Inter_molecular_visitor(this->m_coulomb_threshold)));
        }

        // The energy of each term of energy, in kcal/mol
        template <class FF, class Energy, class Structures>
        static Energy_terms get_energy_terms(const Energy &energy, const std::vector<Conformation> &conformations, const Structures &structures) {
            Energy_terms terms;
            energy.for_each_term(conformations, structures, [&](const char *name, const auto &e) {
                terms.emplace_back(name, T_Biomolecular_complex_energy_data<FF>::Unit_system_traits::value(e));
            });
            return terms;
        }

        // One gradient per molecule, of the size of its conformation, all 0
        static void set_zero_gradients(const std::vector<Conformation> &conformations, Gradients &gradients) {
            gradients.resize(conformations.size());
            for (std::size_t i = 0; i < conformations.size(); i++)
                gradients[i].assign(conformations[i].size(), 0.);
        }

        // The gradient of the potential energy (quantities), in doubles
        template <class FF, class MolarEnergyGradient>
        static void copy_gradient(const MolarEnergyGradient &G, std::vector<double> &gradient) {
            gradient.resize(G.size());
            for (std::size_t p = 0; p < G.size(); p++)
                gradient[p] = T_Biomolecular_complex_energy_data<FF>::Unit_system_traits::value(G[p]);
        }

        template <class FF = ForceField>
        void check_energy(const std::vector<Conformation> &conformations) const {
            if (this->m_covalent_structures_FF_parameterized.size() != m_molecules.size())
                throw std::runtime_error("T_Biomolecular_complex::energy: build_covalent_structures_FF_parameterized was not called");
            if (conformations.size() != m_molecules.size())
                throw std::runtime_error("T_Biomolecular_complex::energy: " + std::to_string(conformations.size()) + " conformations for " + std::to_string(m_molecules.size()) + " molecules");
        }

    private:
        std::string m_name;
        std::vector<std::shared_ptr<Molecular_system>> m_molecular_systems;   // the particle infos and the representations point into them
        std::vector<Molecule> m_molecules;
        std::vector<Conformation> m_conformation;   // m_conformation[i]: the conformation of the molecule i
    };

    // Implementation
    //===============================================================================

    template <class P, class N, class F>
    T_Biomolecular_complex<P, N, F>::T_Biomolecular_complex(const std::string &name, std::shared_ptr<Molecular_system> molecular_system, const Molecular_covalent_structure &file_structure)
        : T_Biomolecular_complex(name, std::vector<std::shared_ptr<Molecular_system>>{molecular_system}, {std::cref(file_structure)}) {}

    template <class P, class N, class F>
    T_Biomolecular_complex<P, N, F>::T_Biomolecular_complex(const std::string &name, const std::vector<std::shared_ptr<Molecular_system>> &molecular_systems,
                                                            const std::vector<std::reference_wrapper<const Molecular_covalent_structure>> &file_structures)
        : m_name(name), m_molecular_systems(molecular_systems) {
        if (molecular_systems.size() != file_structures.size())
            throw std::runtime_error(m_name + ": " + std::to_string(molecular_systems.size()) + " molecular systems for " + std::to_string(file_structures.size()) + " covalent structures");
        for (std::size_t f = 0; f < file_structures.size(); f++)
            build_molecules(f, file_structures[f]);
        build_conformations();
        build_representations();
    }

    template <class P, class N, class F>
    T_Biomolecular_complex<P, N, F>::T_Biomolecular_complex(const std::string &name, std::shared_ptr<Molecular_system> molecular_system, const Molecular_covalent_structure &file_structure,
                                                            const std::vector<std::string> &molecules)
        : m_name(name), m_molecular_systems{molecular_system} {
        build_molecules(0, file_structure, molecules);
        build_conformations();
        build_representations();
    }

    // The molecules of the file f: its chains, grouped by the bonds between two chains (union-find), then by the
    // groups of chains given by the user
    template <class P, class N, class F>
    void T_Biomolecular_complex<P, N, F>::build_molecules(std::size_t f, const Molecular_covalent_structure &file_structure, const std::vector<std::string> &molecules) {
        const auto &graph = file_structure.get_graph();
        std::map<char, char> parent;
        for (auto v : boost::make_iterator_range(boost::vertices(graph)))
            parent.emplace(graph[v].chain_id, graph[v].chain_id);
        auto find = [&](char c) {
            while (parent.at(c) != c)
                c = parent.at(c) = parent.at(parent.at(c));
            return c;
        };
        for (auto e : boost::make_iterator_range(boost::edges(graph))) {
            const char a = find(graph[boost::source(e, graph)].chain_id), b = find(graph[boost::target(e, graph)].chain_id);
            if (a != b)
                parent.at(std::max(a, b)) = std::min(a, b);
        }

        // The groups of the user: each chain exists and is in one group, and two groups share no molecule of bonds
        if (!molecules.empty()) {
            std::map<char, std::size_t> group_of_chain, group_of_root;
            for (std::size_t g = 0; g < molecules.size(); g++)
                for (char c : molecules[g]) {
                    if (!parent.count(c))
                        throw std::runtime_error(m_name + ": no chain " + std::string(1, c) + " (molecule " + molecules[g] + ")");
                    if (!group_of_chain.emplace(c, g).second)
                        throw std::runtime_error(m_name + ": the chain " + std::string(1, c) + " is in two molecules");
                }
            for (const auto &[c, g] : group_of_chain) {
                const auto [it, inserted] = group_of_root.emplace(find(c), g);
                if (!inserted && it->second != g)
                    throw std::runtime_error(m_name + ": the molecules " + molecules[it->second] + " and " + molecules[g] + " split chains linked by covalent bonds");
            }
            for (const std::string &molecule : molecules)
                for (char c : molecule) {
                    const char a = find(molecule[0]), b = find(c);
                    if (a != b)
                        parent.at(std::max(a, b)) = std::min(a, b);
                }
        }

        // The chains of each group, in increasing order; the groups in the order of their first chain
        std::map<char, std::vector<char>> groups;
        for (const auto &[c, p] : parent)
            groups[find(c)].push_back(c);

        for (const auto &[root, chains] : groups) {
            Molecule molecule;
            molecule.m_file = f;
            molecule.m_chains = chains;
            std::vector<Particle_rep> particles;
            for (auto v : boost::make_iterator_range(boost::vertices(graph)))
                if (find(graph[v].chain_id) == root)
                    particles.push_back(v);
            molecule.m_covalent_structure = file_structure.get_sub_structure(particles.begin(), particles.end());
            for (char c : chains)
                molecule.m_covalent_structure.record_type(c, file_structure.get_type(c));

            // The positions in the file of the embedded particles, in the order of their positions in the molecule
            const Molecular_covalent_structure &S = molecule.m_covalent_structure;
            molecule.m_file_positions.assign(S.get_number_of_embedded_particles(), -1);
            for (auto v : boost::make_iterator_range(boost::vertices(S.get_graph())))
                if (S.is_embedded(v))
                    molecule.m_file_positions.at(S.get_particle_linearPosition(v)) = file_structure.get_particle_linearPosition(file_structure.find_particle(S.get_graph()[v]).second);
            m_molecules.push_back(std::move(molecule));
        }
    }

    // The conformation of the complex: the coordinates of the atoms of the embedded particles (Particle_info::atom),
    // those of the first model of each file
    template <class P, class N, class F>
    void T_Biomolecular_complex<P, N, F>::build_conformations() {
        for (std::size_t f = 0; f < m_molecular_systems.size(); f++)
            if (m_molecular_systems[f]->models().size() > 1)
                std::cerr << "Warning: " << m_name << ": file " << f << " has " << m_molecular_systems[f]->models().size() << " models, only the first one is used" << std::endl;

        for (const Molecule &molecule : m_molecules) {
            const Molecular_covalent_structure &S = molecule.m_covalent_structure;
            Conformation C(3 * S.get_number_of_embedded_particles());
            for (auto v : boost::make_iterator_range(boost::vertices(S.get_graph()))) {
                if (!S.is_embedded(v))
                    continue;
                const auto *atom = S.get_graph()[v].atom;
                if (atom == nullptr)
                    throw std::runtime_error(m_name + ": embedded particle without atom");
                const int p = S.get_particle_linearPosition(v);
                C[3 * p] = atom->x();
                C[3 * p + 1] = atom->y();
                C[3 * p + 2] = atom->z();
            }
            m_conformation.push_back(std::move(C));
        }
    }

    // The representations of each molecule, on its conformation: one protein representation with its
    // polypeptide chains, one nucleic acid representation with its polynucleotide chains
    template <class P, class N, class F>
    void T_Biomolecular_complex<P, N, F>::build_representations() {
        for (std::size_t i = 0; i < m_molecules.size(); i++) {
            Molecule &molecule = m_molecules[i];
            auto &model = m_molecular_systems[molecule.m_file]->models().begin()->second;
            const Molecular_covalent_structure &S = molecule.m_covalent_structure;
            const Conformation &C = m_conformation[i];
            for (char c : molecule.m_chains) {
                molecule.m_chain_covalent_structures.push_back(std::make_unique<Molecular_covalent_structure>(S.get_chain(c)));
                Molecular_covalent_structure &S_chain = *molecule.m_chain_covalent_structures.back();

                // The conformation of the chain, from that of the molecule
                Conformation C_chain(3 * S_chain.get_number_of_embedded_particles());
                for (auto v : boost::make_iterator_range(boost::vertices(S_chain.get_graph()))) {
                    if (!S_chain.is_embedded(v))
                        continue;
                    const int i_chain = S_chain.get_particle_linearPosition(v);
                    const int i_molecule = S.get_particle_linearPosition(S.find_particle(S_chain.get_graph()[v]).second);
                    for (int d = 0; d < 3; d++)
                        C_chain[3 * i_chain + d] = C[3 * i_molecule + d];
                }

                auto &chain = model.chains().at(c);
                if (S_chain.get_my_chain_type() == BUILD_PROTEIN) {
                    if (molecule.m_proteins.empty())
                        molecule.m_proteins.push_back(std::make_unique<Protein_representation>());
                    molecule.m_proteins.back()->create_chain(c, chain, S_chain, C_chain);
                } else if (S_chain.get_my_chain_type() == BUILD_NA) {
                    if (molecule.m_nucleic_acids.empty())
                        molecule.m_nucleic_acids.push_back(std::make_unique<Nucleic_acid_representation>());
                    molecule.m_nucleic_acids.back()->create_chain(c, chain, S_chain, C_chain);
                }
            }
        }
    }

} // namespace SBL::CSB
