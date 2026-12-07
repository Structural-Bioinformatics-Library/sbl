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
//                 Augustin Chevallier
// Contact       : sbl-contact@inria.fr
//
//

#ifndef _SBL_CSB_MOLECULAR_COVALENT_STRUCTURE_FF_PARAMETERIZED_HPP_
#define _SBL_CSB_MOLECULAR_COVALENT_STRUCTURE_FF_PARAMETERIZED_HPP_

/**
   \file Molecular_covalent_structure_FF_parameterized.hpp
   \brief The covalent structure the potential energy works on, with the force field parameters of its
   tuples of particles.
   \author Frederic Cazals and Augustin Chevallier and Nelson Feyeux
   \details
   <b>Namespace</b>: SBL::CSB\n
*/

#include <SBL/CSB/Molecular_covalent_structure.hpp>

#include <boost/iterator/counting_iterator.hpp>

#include <algorithm>
#include <array>
#include <cassert>
#include <cstddef>
#include <list>
#include <map>
#include <stdexcept>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

namespace SBL::CSB {

    template <class CovalentStructureBase, class PotentialEnergyParametersLoader>
    class T_Molecular_covalent_structure_FF_parameterized_builder;

    /**
       \sbl_add_package_main_class{Molecular_potential_energy, T_Molecular_covalent_structure_FF_parameterized,
       Covalent structure with the force field parameters of its tuples of particles.,

       \details The structure the energy terms read: its particles\, bonds\, bond angles\, proper and improper
       dihedrals and CMAP pairs\, stored in vectors; the relations 1-2\, 1-3 and 1-4 of its particles; and the
       force field parameters of these tuples (Parameters). Each tuple stores the index of its parameters\, each
       particle the index of its non-bonded parameters. The particles are numbered by their position in the
       conformations: only the placed particles are kept. It is built from a covalent structure of the package
       \sbl_ref_package{Molecular_covalent_structure} and the loaded force field: S(S_base\, parameters_loader).

       \tparam ParticleInfo Information attached to a particle\, as in the package \sbl_ref_package{Molecular_covalent_structure}

       \tparam UnitSystemTraits The unit system of the parameters (T_Unit_system_traits_for_potential_energy)
       }
    */
    template <class ParticleInfo, class UnitSystemTraits>
    class T_Molecular_covalent_structure_FF_parameterized {
    public:
        typedef T_Molecular_covalent_structure_FF_parameterized<ParticleInfo, UnitSystemTraits> Self;

        typedef T_Particle_info_traits<ParticleInfo> Particle_info_traits;
        typedef typename Particle_info_traits::Particle_info Particle_info;
        typedef typename Particle_info_traits::Less Particle_info_less;

        typedef UnitSystemTraits Unit_system_traits;
        typedef typename UnitSystemTraits::Length_quantity Length_quantity;
        typedef typename UnitSystemTraits::Angle_quantity Angle_quantity;
        typedef typename UnitSystemTraits::Molar_energy_quantity Molar_energy_quantity;
        typedef typename UnitSystemTraits::Bond_force_constant_quantity Bond_force_constant_quantity;
        typedef typename UnitSystemTraits::Angle_force_constant_quantity Angle_force_constant_quantity;
        typedef typename UnitSystemTraits::Charge_quantity Charge_quantity;
        typedef typename UnitSystemTraits::LJ_6_quantity LJ_6_quantity;
        typedef typename UnitSystemTraits::LJ_12_quantity LJ_12_quantity;
        typedef typename UnitSystemTraits::Dielectric_constant_quantity Dielectric_constant_quantity;

        //! A term of a proper dihedral, or a periodic term of an improper dihedral: periodicity, phase, force constant
        typedef std::tuple<unsigned, Angle_quantity, Molar_energy_quantity> Torsion_angle_parameters;
        //! A harmonic improper dihedral: 1, equilibrium angle, force constant
        typedef std::tuple<unsigned, Angle_quantity, Angle_force_constant_quantity> Improper_angle_parameters;

        typedef unsigned int Particle_rep;
        typedef std::map<Particle_info, Particle_rep, Particle_info_less> ParticleInfo_to_particleRep_map_type;

        enum Bond_type { SIMPLE_BOND = 1, DOUBLE_BOND = 2, TRIPLE_BOND = 3 };

        //! A bond, and the index of its parameters
        struct Bond_rep {
            Particle_rep atom_1;
            Particle_rep atom_2;
            Bond_type bond_type;
            unsigned int parameter_index;

            friend bool operator<(const Bond_rep &l, const Bond_rep &r) { return std::tie(l.atom_1, l.atom_2) < std::tie(r.atom_1, r.atom_2); }
        };

        //! A bond angle, and the index of its parameters
        struct Bond_angle_rep {
            Particle_rep atom_1;
            Particle_rep atom_2;
            Particle_rep atom_3;
            unsigned int parameter_index;

            friend bool operator<(const Bond_angle_rep &l, const Bond_angle_rep &r) {
                return std::tie(l.atom_1, l.atom_2, l.atom_3) < std::tie(r.atom_1, r.atom_2, r.atom_3);
            }
        };

        //! A proper or improper dihedral, and the index of its first parameters and their number (periodic terms;
        //! 0 for a harmonic improper)
        struct Torsion_angle_rep {
            Particle_rep atom_1;
            Particle_rep atom_2;
            Particle_rep atom_3;
            Particle_rep atom_4;
            unsigned int number_of_periods;
            unsigned int parameter_index;

            friend bool operator<(const Torsion_angle_rep &l, const Torsion_angle_rep &r) {
                return std::tie(l.atom_1, l.atom_2, l.atom_3, l.atom_4) < std::tie(r.atom_1, r.atom_2, r.atom_3, r.atom_4);
            }
        };

        //! The relations of two particles, as a mask: a pair may have several, for instance 1-3 and 1-4 in a ring
        //! of 5 particles
        enum Relation { RELATION_1_2 = 1, RELATION_1_3 = 2, RELATION_1_4 = 4 };

        /**
           \brief The force field parameters of the tuples of particles of the structure, filled by
           T_Molecular_covalent_structure_FF_parameterized_builder: each bond, angle and dihedral stores the index of its
           parameters in these vectors, each particle the index of its non-bonded parameters.
        */
        class Parameters {
        public:
            // bond constants, by Bond_rep::parameter_index
            std::vector<Length_quantity> m_equilibrium_bond_lengths;
            std::vector<Bond_force_constant_quantity> m_bond_length_force_constants;

            // bond angle and Urey-Bradley constants, by Bond_angle_rep::parameter_index
            std::vector<Angle_quantity> m_equilibrium_bond_angles;
            std::vector<Angle_force_constant_quantity> m_bond_angle_force_constants;
            std::vector<Length_quantity> m_Urey_Bradley_equilibrium_constants;
            std::vector<Bond_force_constant_quantity> m_Urey_Bradley_force_constants;

            // BLN: secondary structure type of each particle, and the four dihedral coefficients of each type
            std::vector<unsigned> m_secondary_structure;
            std::vector<Molar_energy_quantity> m_dihedral_coefficients;

            //! The Lennard-Jones constants of a pair of types: epsilon (before the 1-4 scaling factor),
            //! repulsive (4 sigma^12) and attractive (-4 sigma^6) constants; the same for the 1-4 pairs, which
            //! differ if the force field gives the sigmas and epsilons of the 1-4 pairs (CHARMM)
            struct Pair_constants {
                Molar_energy_quantity epsilon = Molar_energy_quantity();
                LJ_12_quantity repulsive = LJ_12_quantity();
                LJ_6_quantity attractive = LJ_6_quantity();
                Molar_energy_quantity epsilon14 = Molar_energy_quantity();
                LJ_12_quantity repulsive14 = LJ_12_quantity();
                LJ_6_quantity attractive14 = LJ_6_quantity();
            };

            // Lennard-Jones constants of each pair of types of the structure, at a * m_number_of_types + b
            // (a, b: the non-bonded parameters indices of the particles): from the sigmas and epsilons of the
            // types, or, for BLN, the constants the force field gives per pair of types
            std::size_t m_number_of_types = 0;
            std::vector<Pair_constants> m_pair_constants;

            // dihedral constants, by Torsion_angle_rep::parameter_index: the terms of a dihedral are consecutive.
            // An improper dihedral has periodic terms (Amber; Torsion_angle_rep::number_of_periods > 0), or a
            // harmonic term (CHARMM; number_of_periods = 0)
            std::vector<Torsion_angle_parameters> m_torsion_angle_parameters;
            std::vector<Torsion_angle_parameters> m_improper_periodic_parameters;
            std::vector<Improper_angle_parameters> m_improper_angle_parameters;

            //! A CMAP pair of dihedrals: the positions of its five particles (phi = 0-1-2-3, psi = 1-2-3-4)
            //! and the index of its grid in m_cmap_grids
            struct Cmap_pair {
                std::array<unsigned, 5> atoms = {};
                unsigned grid = 0;
            };

            //! The CMAP pairs of the structure, and the CMAP grids of the force field: their size, and the 16
            //! bicubic coefficients of each cell (i, j) at [i + size j], c[4 a + b] multiplying t^a u^b, t and u
            //! being the positions of phi and psi in the cell (T_Potential_energy_parameters_loader::Cmap_grid)
            std::vector<Cmap_pair> m_cmap_pairs;
            std::vector<unsigned> m_cmap_grid_sizes;
            std::vector<std::vector<std::array<Molar_energy_quantity, 16>>> m_cmap_grid_coefficients;

            // non-bonded constants, by the non-bonded parameters index of the particle (the 1-4 ones: empty if
            // the force field does not give them)
            std::vector<Length_quantity> m_sigma_constants;
            std::vector<Molar_energy_quantity> m_Lennard_Jones_epsilon_constants;
            std::vector<Length_quantity> m_sigma14_constants;
            std::vector<Molar_energy_quantity> m_Lennard_Jones_epsilon14_constants;
            std::vector<Charge_quantity> m_electrostatic_charges;

            // scaling factors of the force field
            double m_LJ_scale = 1;
            double m_Coulomb_scale = 1;
            double m_LJ14_scale = 1;
            double m_Coulomb14_scale = 1;

            bool m_ignore_1_3_interactions = false;

            //! The mixing rules (Lorentz-Berthelot): -4 sigma^6, sigma being the mean of the sigmas
            static LJ_6_quantity attractive_constant(const Length_quantity &sigma_p, const Length_quantity &sigma_q) {
                Length_quantity v = 0.5 * (sigma_p + sigma_q);
                auto v2 = v * v;
                return -4. * v2 * v2 * v2;
            }

            //! 4 sigma^12, sigma being the mean of the sigmas
            static LJ_12_quantity repulsive_constant(const Length_quantity &sigma_p, const Length_quantity &sigma_q) {
                Length_quantity v = 0.5 * (sigma_p + sigma_q);
                auto v2 = v * v;
                LJ_6_quantity v6 = v2 * v2 * v2;
                LJ_12_quantity v12 = 4. * v6 * v6;
                return v12;
            }

            //! sqrt(epsilon_p epsilon_q)
            static Molar_energy_quantity epsilon_constant(const Molar_energy_quantity &epsilon_p, const Molar_energy_quantity &epsilon_q) {
                Molar_energy_quantity eps = 1. * UnitSystemTraits::energy_unit / UnitSystemTraits::amount_unit;
                eps *= CGAL::sqrt(UnitSystemTraits::value(epsilon_p) * UnitSystemTraits::value(epsilon_q));
                return eps;
            }
        };

        typedef boost::iterators::counting_iterator<int> Particles_iterator;
        typedef typename std::vector<Bond_rep>::const_iterator Bonds_iterator;
        typedef typename std::list<Bond_rep>::const_iterator Incident_bonds_iterator;
        typedef typename std::vector<Bond_angle_rep>::const_iterator Bond_angles_iterator;
        typedef typename std::vector<Torsion_angle_rep>::const_iterator Dihedral_angles_iterator;
        typedef typename std::vector<Torsion_angle_rep>::const_iterator Improper_angles_iterator;
        typedef typename std::vector<typename Parameters::Cmap_pair>::const_iterator Cmap_pairs_iterator;

    private:
        std::vector<Particle_info> m_particles_vec;
        std::vector<unsigned> m_non_bonded_parameters_index_vec;
        std::vector<Bond_rep> m_bonds_rep_vec;
        std::vector<std::list<Bond_rep>> m_incident_bonds_rep_vec;
        std::vector<Bond_angle_rep> m_bond_angle_rep_vec;
        std::vector<Torsion_angle_rep> m_improper_angle_rep_vec;
        std::vector<Torsion_angle_rep> m_dihedral_angle_rep_vec;

        // The tuples of particles by the key of their positions (see the builder)
        std::unordered_map<std::size_t, Bond_rep> m_particles_to_bond;
        std::unordered_map<std::size_t, Bond_angle_rep> m_bonds_to_bond_angle;
        std::unordered_map<std::size_t, Torsion_angle_rep> m_bonds_to_dihedral_angle;
        std::unordered_map<std::size_t, Torsion_angle_rep> m_bonds_to_improper_angle;

        ParticleInfo_to_particleRep_map_type m_particleInfo_to_particleRep;

        // Relations 1-2, 1-3 and 1-4 between particles, as lists instead of n x n tables (bug B16):
        // the partners of the particle p are m_relation_partners[m_relations_begin[p]] to
        // m_relation_partners[m_relations_begin[p + 1] - 1], sorted, with their relations in
        // m_relation_masks (RELATION_1_2 | RELATION_1_3 | RELATION_1_4).
        std::vector<std::size_t> m_relations_begin;
        std::vector<Particle_rep> m_relation_partners;
        std::vector<unsigned char> m_relation_masks;

        // A representative particle of each molecule (connected component), and that of the molecule of each particle
        std::vector<unsigned> m_molecules;
        std::vector<unsigned> m_molecule;

        Parameters m_parameters;

    public:
        //! \name Construction
        //! @{

        //! An empty structure
        T_Molecular_covalent_structure_FF_parameterized() = default;

        //! The structure of S_base, with the parameters of the force field read by parameters_loader
        //! (SBL::IO::T_Potential_energy_parameters_loader, loaded). Throws std::runtime_error if the force field is
        //! not loaded, or does not cover the structure (a particle without type, a tuple without parameters).
        template <class CovalentStructureBase, class PotentialEnergyParametersLoader>
        T_Molecular_covalent_structure_FF_parameterized(const CovalentStructureBase &S_base, const PotentialEnergyParametersLoader &parameters_loader) {
            if (!parameters_loader.is_loaded())
                throw std::runtime_error("T_Molecular_covalent_structure_FF_parameterized: the force field is not loaded (parameters_loader.load())");
            T_Molecular_covalent_structure_FF_parameterized_builder<CovalentStructureBase, PotentialEnergyParametersLoader>()(S_base, *this);
        }

        //! @}
        //! \name Filled by T_Molecular_covalent_structure_FF_parameterized_builder
        //! @{

        std::vector<Particle_info> &get_particles() { return m_particles_vec; }
        std::vector<Bond_rep> &get_bonds() { return m_bonds_rep_vec; }
        std::vector<std::list<Bond_rep>> &get_incident_bonds() { return m_incident_bonds_rep_vec; }
        std::vector<Bond_angle_rep> &get_bond_angles() { return m_bond_angle_rep_vec; }
        std::vector<Torsion_angle_rep> &get_proper_angles() { return m_dihedral_angle_rep_vec; }
        std::vector<Torsion_angle_rep> &get_improper_angles() { return m_improper_angle_rep_vec; }

        std::unordered_map<std::size_t, Bond_rep> &get_particles_to_bond_map() { return m_particles_to_bond; }
        std::unordered_map<std::size_t, Bond_angle_rep> &get_bonds_to_bond_angle_map() { return m_bonds_to_bond_angle; }
        std::unordered_map<std::size_t, Torsion_angle_rep> &get_bonds_to_proper_angle_map() { return m_bonds_to_dihedral_angle; }
        std::unordered_map<std::size_t, Torsion_angle_rep> &get_bonds_to_improper_angle_map() { return m_bonds_to_improper_angle; }
        ParticleInfo_to_particleRep_map_type &get_info_map() { return m_particleInfo_to_particleRep; }

        std::vector<unsigned> &get_molecules_vec() { return m_molecules; }
        std::vector<unsigned> &get_molecule_vec() { return m_molecule; }

        void set_non_bonded_parameters_index(Particle_rep p, unsigned i) {
            if (m_non_bonded_parameters_index_vec.size() < m_particles_vec.size())
                m_non_bonded_parameters_index_vec.resize(m_particles_vec.size(), unsigned(-1));
            m_non_bonded_parameters_index_vec[p] = i;
        }

        //! The relations of each particle p (n + 1 offsets, then the partners of each particle, sorted, and
        //! their masks)
        void set_relations(std::vector<std::size_t> begin, std::vector<Particle_rep> partners, std::vector<unsigned char> masks) {
            m_relations_begin = std::move(begin);
            m_relation_partners = std::move(partners);
            m_relation_masks = std::move(masks);
        }

        Parameters &get_parameters() { return m_parameters; }

        //! @}
        //! \name Particles
        //! @{

        unsigned get_number_of_particles() const { return m_particles_vec.size(); }
        unsigned get_number_of_embedded_particles() const { return m_particles_vec.size(); }

        Particle_info get_particle_info(Particle_rep p) const { return m_particles_vec[p]; }
        unsigned get_non_bonded_parameters_index(Particle_rep p) const { return m_non_bonded_parameters_index_vec[p]; }

        //! The position of p in the conformations: p itself, the particles being numbered by their position
        int get_particle_linearPosition(Particle_rep p) const { return p; }

        template <class Conformation>
        typename T_Conformation_traits<Conformation>::FT get_x(const Conformation &C, Particle_rep p) const { return T_Conformation_traits<Conformation>::at(C, 3 * p); }

        template <class Conformation>
        typename T_Conformation_traits<Conformation>::FT get_y(const Conformation &C, Particle_rep p) const { return T_Conformation_traits<Conformation>::at(C, 3 * p + 1); }

        template <class Conformation>
        typename T_Conformation_traits<Conformation>::FT get_z(const Conformation &C, Particle_rep p) const { return T_Conformation_traits<Conformation>::at(C, 3 * p + 2); }

        //! The particles, all of them placed: is_embedded has no effect (nor for the tuples below)
        Particles_iterator particles_begin(bool is_embedded = true) const { return Particles_iterator(0); }
        Particles_iterator particles_end(bool is_embedded = true) const { return Particles_iterator(m_particles_vec.size()); }

        //! @}
        //! \name Relations 1-2, 1-3 and 1-4
        //! @{

        //! The relations of the particles p and q (RELATION_1_2 | RELATION_1_3 | RELATION_1_4), 0 if none
        unsigned char get_relations(const Particle_rep &p, const Particle_rep &q) const {
            if (std::size_t(p) + 1 >= m_relations_begin.size())
                return 0;
            const auto first = m_relation_partners.begin() + m_relations_begin[p];
            const auto last = m_relation_partners.begin() + m_relations_begin[p + 1];
            const auto it = std::lower_bound(first, last, q);
            return (it != last && *it == q) ? m_relation_masks[it - m_relation_partners.begin()] : 0;
        }

        bool are_1_2(const Particle_rep &p, const Particle_rep &q) const { return (get_relations(p, q) & RELATION_1_2) != 0; }
        bool are_1_3(const Particle_rep &p, const Particle_rep &q) const { return (get_relations(p, q) & RELATION_1_3) != 0; }
        bool are_1_4(const Particle_rep &p, const Particle_rep &q) const { return (get_relations(p, q) & RELATION_1_4) != 0; }

        //! @}
        //! \name Tuples of particles
        //! @{

        std::pair<Particle_rep, Particle_rep> get_particles(Bond_rep b) const { return {b.atom_1, b.atom_2}; }

        //! The i-th bond of an angle (i < 2)
        Bond_rep get_bond(Bond_angle_rep b, unsigned i) const {
            Bond_rep bond;
            bond.atom_1 = i == 0 ? b.atom_1 : b.atom_2;
            bond.atom_2 = i == 0 ? b.atom_2 : b.atom_3;
            return bond;
        }

        //! The i-th bond of a dihedral (i < 3)
        Bond_rep get_bond(Torsion_angle_rep b, unsigned i) const {
            Bond_rep bond;
            bond.atom_1 = get_particle_rep(b, i);
            bond.atom_2 = get_particle_rep(b, i + 1);
            return bond;
        }

        Particle_rep get_particle_rep(Bond_rep b, unsigned i) const {
            assert(i < 2);
            return i == 0 ? b.atom_1 : b.atom_2;
        }

        Particle_rep get_particle_rep(Bond_angle_rep b, unsigned i) const {
            assert(i < 3);
            return i == 0 ? b.atom_1 : i == 1 ? b.atom_2 : b.atom_3;
        }

        Particle_rep get_particle_rep(Torsion_angle_rep b, unsigned i) const {
            assert(i < 4);
            return i == 0 ? b.atom_1 : i == 1 ? b.atom_2 : i == 2 ? b.atom_3 : b.atom_4;
        }

        //! The bond p-q, if any
        std::pair<bool, Bond_rep> get_bond_rep(Particle_rep p, Particle_rep q) const {
            const std::size_t n = std::size_t(p) * get_number_of_embedded_particles() + q; // 64 bits, as when the table is filled
            const auto find = m_particles_to_bond.find(n);
            // Not found: (false, Bond_rep()), without reading end() (bug B28)
            if (find == m_particles_to_bond.end())
                return std::make_pair(false, Bond_rep());
            return std::make_pair(true, find->second);
        }

        //! The angle of the bonds b_1 and b_2, if any
        std::pair<bool, Bond_angle_rep> get_bond_angle_rep(Bond_rep b_1, Bond_rep b_2) const {
            if (b_1.atom_2 != b_2.atom_1)
                return std::make_pair(false, Bond_angle_rep());
            const std::size_t n = get_number_of_embedded_particles();
            const auto find = m_bonds_to_bond_angle.find((std::size_t(b_1.atom_1) * n + b_2.atom_1) * n + b_2.atom_2);
            if (find == m_bonds_to_bond_angle.end())
                return std::make_pair(false, Bond_angle_rep());
            return std::make_pair(true, find->second);
        }

        //! The proper dihedral of the bonds b_1, b_2 and b_3, if any
        std::pair<bool, Torsion_angle_rep> get_torsion_angle_rep(Bond_rep b_1, Bond_rep b_2, Bond_rep b_3) const {
            if (b_1.atom_2 != b_2.atom_1 && b_1.atom_2 != b_3.atom_1)
                return std::make_pair(false, Torsion_angle_rep());
            const std::size_t n = get_number_of_embedded_particles();
            const auto find = m_bonds_to_dihedral_angle.find(((std::size_t(b_1.atom_1) * n + b_2.atom_1) * n + b_2.atom_2) * n + b_3.atom_2);
            if (find == m_bonds_to_dihedral_angle.end())
                return std::make_pair(false, Torsion_angle_rep());
            return std::make_pair(true, find->second);
        }

        Bonds_iterator bonds_begin(bool is_embedded = true) const { return m_bonds_rep_vec.begin(); }
        Bonds_iterator bonds_end(bool is_embedded = true) const { return m_bonds_rep_vec.end(); }

        Incident_bonds_iterator incident_bonds_begin(Particle_rep p, bool is_embedded = true) const { return m_incident_bonds_rep_vec[p].begin(); }
        Incident_bonds_iterator incident_bonds_end(Particle_rep p, bool is_embedded = true) const { return m_incident_bonds_rep_vec[p].end(); }

        //! The bond angles (u, v, w), (u, v) and (v, w) being bonds
        Bond_angles_iterator bond_angles_begin(bool is_embedded = true) const { return m_bond_angle_rep_vec.begin(); }
        Bond_angles_iterator bond_angles_end(bool is_embedded = true) const { return m_bond_angle_rep_vec.end(); }

        //! The proper dihedrals (u, v, w, t), (u, v), (v, w) and (w, t) being bonds
        Dihedral_angles_iterator dihedral_angles_begin(bool is_embedded = true) const { return m_dihedral_angle_rep_vec.begin(); }
        Dihedral_angles_iterator dihedral_angles_end(bool is_embedded = true) const { return m_dihedral_angle_rep_vec.end(); }

        //! The improper dihedrals, as the force field defines them
        Improper_angles_iterator improper_angles_begin(bool is_embedded = true) const { return m_improper_angle_rep_vec.begin(); }
        Improper_angles_iterator improper_angles_end(bool is_embedded = true) const { return m_improper_angle_rep_vec.end(); }

        //! The CMAP pairs of dihedrals
        Cmap_pairs_iterator cmap_pairs_begin(bool is_embedded = true) const { return m_parameters.m_cmap_pairs.begin(); }
        Cmap_pairs_iterator cmap_pairs_end(bool is_embedded = true) const { return m_parameters.m_cmap_pairs.end(); }

        //! @}
        //! \name Molecules (connected components)
        //! @{

        template <class OutputIterator>
        OutputIterator get_molecules(OutputIterator out) const { return std::copy(m_molecules.begin(), m_molecules.end(), out); }

        //! The particles of the molecule whose representative is p
        template <class OutputIterator>
        OutputIterator get_particles_in_molecule(std::size_t p, OutputIterator out) const {
            for (std::size_t i = 0; i < m_molecule.size(); i++)
                if (m_molecule[i] == p)
                    *out++ = i;
            return out;
        }

        //! @}
        //! \name Parameters of the tuples of particles, read by the energy terms
        //! @{

        const Parameters &get_parameters() const { return m_parameters; }

        Length_quantity get_equilibrium_bond_length(const Bond_rep &b) const { return at(m_parameters.m_equilibrium_bond_lengths, b.parameter_index); }
        Bond_force_constant_quantity get_bond_length_force_constant(const Bond_rep &b) const { return at(m_parameters.m_bond_length_force_constants, b.parameter_index); }

        Angle_quantity get_equilibrium_bond_angle(const Bond_angle_rep &b) const { return at(m_parameters.m_equilibrium_bond_angles, b.parameter_index); }
        Angle_force_constant_quantity get_bond_angle_force_constant(const Bond_angle_rep &b) const { return at(m_parameters.m_bond_angle_force_constants, b.parameter_index); }

        //! Urey-Bradley (CHARMM): the distance of the first and third particles of the angle
        Length_quantity get_equilibrium_Urey_Bradley(const Bond_angle_rep &b) const { return at(m_parameters.m_Urey_Bradley_equilibrium_constants, b.parameter_index); }
        Bond_force_constant_quantity get_Urey_Bradley_force_constant(const Bond_angle_rep &b) const { return at(m_parameters.m_Urey_Bradley_force_constants, b.parameter_index); }

        //! The periodic terms of a proper dihedral: their number, and the i-th one
        unsigned get_torsion_angle_number_of_periods(const Torsion_angle_rep &b) const { return b.number_of_periods; }
        Torsion_angle_parameters get_torsion_angle_parameters(const Torsion_angle_rep &b, unsigned i) const { return at(m_parameters.m_torsion_angle_parameters, b.parameter_index + i); }

        //! An improper dihedral: the number of its periodic terms (0: harmonic improper), the i-th one, or its harmonic term
        unsigned get_improper_angle_number_of_periods(const Torsion_angle_rep &b) const { return b.number_of_periods; }
        Torsion_angle_parameters get_improper_angle_periodic_parameters(const Torsion_angle_rep &b, unsigned i) const { return at(m_parameters.m_improper_periodic_parameters, b.parameter_index + i); }
        Improper_angle_parameters get_improper_angle_parameters(const Torsion_angle_rep &b) const { return at(m_parameters.m_improper_angle_parameters, b.parameter_index); }

        //! CMAP: the size of a grid, and the 16 bicubic coefficients of its cell (i, j) at i + size j
        unsigned get_cmap_grid_size(unsigned grid) const { return at(m_parameters.m_cmap_grid_sizes, grid); }
        const std::array<Molar_energy_quantity, 16> &get_cmap_cell_coefficients(unsigned grid, unsigned cell) const { return at(at(m_parameters.m_cmap_grid_coefficients, grid), cell); }

        //! BLN: the i-th of the four dihedral coefficients of the secondary structure element of p
        Molar_energy_quantity get_dihedral_coefficient(const Particle_rep &p, unsigned i) const {
            assert(i < 4);
            return at(m_parameters.m_dihedral_coefficients, at(m_parameters.m_secondary_structure, p) * 4 + i);
        }

        Charge_quantity get_electrostatic_charge(const Particle_rep &p) const { return at(m_parameters.m_electrostatic_charges, get_non_bonded_parameters_index(p)); }

        //! The Lennard-Jones sigma and epsilon of the particle p (non 1-4 pairs, before the scaling factor of the
        //! force field): those of the mixing rules. The epsilon throws if the force field gives none (BLN).
        Length_quantity get_Lennard_Jones_sigma(const Particle_rep &p) const { return sigma(p); }
        Molar_energy_quantity get_Lennard_Jones_epsilon(const Particle_rep &p) const {
            if (m_parameters.m_Lennard_Jones_epsilon_constants.empty())
                throw std::runtime_error("T_Molecular_covalent_structure_FF_parameterized::get_Lennard_Jones_epsilon: no epsilon per particle in this force field");
            return at(m_parameters.m_Lennard_Jones_epsilon_constants, get_non_bonded_parameters_index(p));
        }

        //! The Lennard-Jones constants of the particles p and q of the structure, from their relations
        //! (get_relations, looked up once for all the constants of the pair): epsilon (with its 1-4 scaling factor),
        //! repulsive and attractive constants
        std::tuple<Molar_energy_quantity, LJ_12_quantity, LJ_6_quantity> get_Lennard_Jones_parameters(const Particle_rep &p, const Particle_rep &q, unsigned char relations) const {
            if (m_parameters.m_ignore_1_3_interactions && (relations & RELATION_1_3)) {
                const Molar_energy_quantity epsilon = 0;
                const LJ_12_quantity repulsive = 0;
                const LJ_6_quantity attractive = 0;
                return {epsilon, repulsive, attractive};
            }
            const typename Parameters::Pair_constants &c = pair_constants(p, q);
            if (relations & RELATION_1_4)
                return {c.epsilon14 * m_parameters.m_LJ14_scale, c.repulsive14, c.attractive14};
            return {c.epsilon * m_parameters.m_LJ_scale, c.repulsive, c.attractive};
        }

        //! The Coulomb constants of the particles p and q of the structure, from their relations: dielectric
        //! constant (with its 1-4 scaling factor; 0: no Coulomb energy) and the charges of p and q
        std::tuple<Dielectric_constant_quantity, Charge_quantity, Charge_quantity> get_Coulomb_parameters(const Particle_rep &p, const Particle_rep &q, unsigned char relations) const {
            Dielectric_constant_quantity dielectric = 0;
            if (!m_parameters.m_ignore_1_3_interactions || !(relations & RELATION_1_3))
                dielectric = dielectric_constant((relations & RELATION_1_4) ? m_parameters.m_Coulomb14_scale : m_parameters.m_Coulomb_scale);
            return {dielectric, get_electrostatic_charge(p), get_electrostatic_charge(q)};
        }

        // The constants of a particle p of this structure and a particle q of another structure S: they are never
        // 1-2, 1-3 or 1-4. Each particle has the parameters of its structure; the scaling factors are those of this
        // structure, the force field being the same for all the structures. The types of two structures are not
        // indexed alike: the constants come from the sigmas and epsilons of the particles. The Lennard-Jones
        // constants given per pair of types (BLN) are not supported.
        LJ_6_quantity get_Lennard_Jones_attractive_constant(const Particle_rep &p, const Self &S, const Particle_rep &q) const { return Parameters::attractive_constant(sigma(p), S.sigma(q)); }
        LJ_12_quantity get_Lennard_Jones_repulsive_constant(const Particle_rep &p, const Self &S, const Particle_rep &q) const { return Parameters::repulsive_constant(sigma(p), S.sigma(q)); }

        //! scale * sqrt(epsilon_p epsilon_q), or scale if there are no epsilons
        Molar_energy_quantity get_Lennard_Jones_epsilon_constant(const Particle_rep &p, const Self &S, const Particle_rep &q) const {
            const Parameters &Pj = S.get_parameters();
            Molar_energy_quantity eps = 1. * UnitSystemTraits::energy_unit / UnitSystemTraits::amount_unit;
            if (!m_parameters.m_Lennard_Jones_epsilon_constants.empty() && !Pj.m_Lennard_Jones_epsilon_constants.empty())
                eps = Parameters::epsilon_constant(at(Pj.m_Lennard_Jones_epsilon_constants, S.get_non_bonded_parameters_index(q)), at(m_parameters.m_Lennard_Jones_epsilon_constants, get_non_bonded_parameters_index(p)));
            eps *= m_parameters.m_LJ_scale;
            return eps;
        }

        Dielectric_constant_quantity get_dielectric_constant(const Particle_rep &p, const Self &S, const Particle_rep &q) const { return dielectric_constant(m_parameters.m_Coulomb_scale); }

        //! @}

    private:
        //! v[i], i checked by an assertion: the indices are those T_Molecular_covalent_structure_FF_parameterized_builder stores
        template <class Vector>
        static const typename Vector::value_type &at(const Vector &v, std::size_t i) {
            assert(i < v.size());
            return v[i];
        }

        Length_quantity sigma(const Particle_rep &p) const { return at(m_parameters.m_sigma_constants, get_non_bonded_parameters_index(p)); }

        const typename Parameters::Pair_constants &pair_constants(const Particle_rep &p, const Particle_rep &q) const {
            return at(m_parameters.m_pair_constants, get_non_bonded_parameters_index(p) * m_parameters.m_number_of_types + get_non_bonded_parameters_index(q));
        }

        static Dielectric_constant_quantity dielectric_constant(double scale) {
            auto eps = 1. * UnitSystemTraits::charge_unit * UnitSystemTraits::charge_unit / UnitSystemTraits::length_unit / UnitSystemTraits::energy_unit * UnitSystemTraits::amount_unit;
            eps /= scale;
            return eps;
        }
    }; // end class T_Molecular_covalent_structure_FF_parameterized

} // namespace SBL::CSB

#include <SBL/CSB/Molecular_covalent_structure_FF_parameterized_builder.hpp>

#endif // _SBL_CSB_MOLECULAR_COVALENT_STRUCTURE_FF_PARAMETERIZED_HPP_
