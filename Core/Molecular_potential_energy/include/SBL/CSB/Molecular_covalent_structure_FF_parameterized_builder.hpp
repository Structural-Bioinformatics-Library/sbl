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


#ifndef _SBL_CSB_MOLECULAR_COVALENT_STRUCTURE_FF_PARAMETERIZED_BUILDER_HPP_
#define _SBL_CSB_MOLECULAR_COVALENT_STRUCTURE_FF_PARAMETERIZED_BUILDER_HPP_

/**
   \file Molecular_covalent_structure_FF_parameterized_builder.hpp
   \brief Builds the covalent structure the potential energy works on, with its force field parameters.
   \author Frederic Cazals and Augustin Chevallier and Tom Dreyfus and Nelson Feyeux
   \details
   <b>Namespace</b>: SBL::CSB\n
*/

#include <SBL/CSB/Molecular_covalent_structure_FF_parameterized.hpp>
#include <SBL/IO/Potential_energy_parameters_loader.hpp>
#include <SBL/CSB/Particle_info_traits.hpp>

#include <algorithm>
#include <array>
#include <iostream>
#include <iterator>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

namespace SBL::CSB {

    /**
       \sbl_add_package_main_class{Molecular_potential_energy, T_Molecular_covalent_structure_FF_parameterized_builder,

       Builds the covalent structure the potential energy works on\, with its force field parameters.,

       \details Builds from a covalent structure and the loaded force field the T_Molecular_covalent_structure_FF_parameterized
       the energy works on: its tuples of particles and their parameters\, looked up once per tuple of classes
       (bonded terms) and once per type (non-bonded terms). Throws std::runtime_error if the force field does not
       cover the structure (a particle without type\, a tuple without parameters).

       \tparam CovalentStructureBase The covalent structure\, as defined in the package \sbl_ref_package{Molecular_covalent_structure}

       \tparam PotentialEnergyParametersLoader The force field loader\, SBL::IO::T_Potential_energy_parameters_loader\, once loaded
       }
    */
    template <class CovalentStructureBase, class PotentialEnergyParametersLoader>
    class T_Molecular_covalent_structure_FF_parameterized_builder {
    public:
        typedef typename CovalentStructureBase::Particle_info Particle_info;
        typedef typename PotentialEnergyParametersLoader::Unit_system_traits Unit_system_traits;
        typedef T_Molecular_covalent_structure_FF_parameterized<Particle_info, Unit_system_traits> Covalent_structure;

    private:
        typedef PotentialEnergyParametersLoader Base;
        typedef typename CovalentStructureBase::Particle_rep Base_rep;

    public:
        void operator()(const CovalentStructureBase &C, Covalent_structure &C_opti) {
            // The parameters of C_opti, rebuilt from the loader
            typename Covalent_structure::Parameters &P = C_opti.get_parameters();
            P = typename Covalent_structure::Parameters();
            P.m_LJ_scale = Base::s_fudge_LJ_constant;
            P.m_LJ14_scale = Base::s_fudge_LJ14_constant;
            P.m_Coulomb_scale = Base::s_fudge_QQ_constant;
            P.m_Coulomb14_scale = Base::s_fudge_QQ14_constant;
            P.m_ignore_1_3_interactions = Base::s_ignore_1_3_interactions;

            const std::size_t n = C.get_number_of_embedded_particles();

            // Force field type of a particle, from its name, as the loader names it. The names without
            // type and the tuples without parameters are counted and reported at the end (bug B7: they
            // used to get silently the parameters of the type 0, or none).
            std::set<std::string> unknown_types;
            std::size_t missing_bonds = 0, missing_angles = 0, missing_torsions = 0, missing_non_bonded = 0;
            auto type_index = [&](Base_rep p) -> unsigned {
                const std::string name = Base::get_particle_type(C, p);
                auto f = Base::s_name_to_index.find(name);
                if (f != Base::s_name_to_index.end())
                    return f->second;
                unknown_types.insert(name);
                return 0;
            };
            // Force field class of a particle, as an integer: the bonded parameters depend on the classes
            // only, so that the tuples of the same classes share their entry. A name without type has a class
            // of its own, without parameters.
            std::map<std::string, unsigned> class_ids;
            auto class_id = [&](Base_rep p) -> unsigned {
                const std::string name = Base::get_particle_type(C, p);
                auto f = Base::s_name_to_index.find(name);
                std::string c = "?" + name;
                if (f != Base::s_name_to_index.end()) {
                    auto t = Base::s_index_to_type.find(f->second);
                    c = t == Base::s_index_to_type.end() ? std::string() : t->second;
                } else
                    unknown_types.insert(name);
                return class_ids.emplace(c, class_ids.size()).first->second;
            };
            // The positions in the conformation and the classes of the particles of a tuple
            auto read_tuple = [&](const auto &t, auto &positions, auto &classes) {
                for (std::size_t i = 0; i < positions.size(); i++) {
                    positions[i] = C.get_particle_linearPosition(C.get_particle_rep(t, i));
                    classes[i] = class_id(C.get_particle_rep(t, i));
                }
            };
            // Key of a tuple of positions in the maps of the optimal structure
            auto key = [n](const auto &positions) {
                std::size_t k = 0;
                for (auto a : positions)
                    k = k * n + a;
                return k;
            };

            // particles: the non-bonded parameters index of a particle is the rank of its type among the
            // types of the structure, always valid. Each table of the loader that is not empty (sigma,
            // epsilon, charges) gives one entry per type, 0 for a type it lacks (reported at the end).
            std::map<unsigned, unsigned> particle_parameters_map;
            std::vector<Base_rep> type_particles;
            auto non_bonded_value = [&](const auto &table, unsigned type, auto &values) {
                if (table.empty())
                    return;
                auto f = table.find(type);
                if (f == table.end())
                    ++missing_non_bonded;
                values.push_back(f == table.end() ? typename std::decay_t<decltype(table)>::mapped_type() : f->second);
            };

            C_opti.get_particles().resize(n);

            for (auto it = C.particles_begin(); it != C.particles_end(); it++) {
                unsigned i1 = type_index(*it);
                if (particle_parameters_map.find(i1) == particle_parameters_map.end()) {
                    const unsigned index = particle_parameters_map.size();
                    non_bonded_value(Base::s_Lennard_Jones_sigma_constants, i1, P.m_sigma_constants);
                    non_bonded_value(Base::s_Lennard_Jones_epsilon_constants, i1, P.m_Lennard_Jones_epsilon_constants);
                    non_bonded_value(Base::s_electrostatic_charges, i1, P.m_electrostatic_charges);
                    non_bonded_value(Base::s_Lennard_Jones_sigma14_constants, i1, P.m_sigma14_constants);
                    non_bonded_value(Base::s_Lennard_Jones_epsilon14_constants, i1, P.m_Lennard_Jones_epsilon14_constants);
                    particle_parameters_map[i1] = index;
                    type_particles.push_back(*it);
                }
                // a particle of the type whose name has a type, for reading the constants of the pairs of types (BLN)
                else if (!Base::s_name_to_index.count(Base::get_particle_type(C, type_particles[particle_parameters_map[i1]])))
                    type_particles[particle_parameters_map[i1]] = *it;
                C_opti.set_non_bonded_parameters_index(C.get_particle_linearPosition(*it), particle_parameters_map[i1]);
                C_opti.get_particles()[C.get_particle_linearPosition(*it)] = C.get_graph()[*it];
                C_opti.get_info_map().insert(std::make_pair(C.get_graph()[*it], C.get_particle_linearPosition(*it)));
            }

            // Relations 1-2, 1-3 and 1-4 (bug B16): the partners of each particle, found from its
            // bonds in O(n), with the definitions of are_1_2, are_1_3 and are_1_4 of the covalent
            // structure, through the bonds between placed particles: q is 1-2 if bonded to p, 1-3 if
            // bonded to a neighbor a of p, 1-4 if bonded to a neighbor b != p of a neighbor a != q of p.
            {
                using Optimal_rep = typename Covalent_structure::Particle_rep;
                const std::size_t n_placed = C_opti.get_particles().size();
                std::vector<std::map<Optimal_rep, unsigned char>> relations(n_placed);
                auto neighbors = [&](Base_rep p) {
                    std::vector<Base_rep> v;
                    for (auto b = C.incident_bonds_begin(p); b != C.incident_bonds_end(p); ++b)
                        v.push_back(C.get_particles(*b).second);
                    return v;
                };
                auto add = [&](std::size_t ip, Base_rep q, unsigned char relation) {
                    const int iq = C.get_particle_linearPosition(q);
                    if (iq >= 0)
                        relations[ip][Optimal_rep(iq)] |= relation;
                };
                for (auto it = C.particles_begin(); it != C.particles_end(); it++) {
                    const auto p = *it;
                    const std::size_t ip = C.get_particle_linearPosition(p);
                    for (auto a : neighbors(p)) {
                        add(ip, a, Covalent_structure::RELATION_1_2);
                        for (auto b : neighbors(a)) {
                            if (b == p)
                                continue;
                            add(ip, b, Covalent_structure::RELATION_1_3);
                            for (auto q : neighbors(b))
                                if (q != a && q != p)
                                    add(ip, q, Covalent_structure::RELATION_1_4);
                        }
                    }
                }
                std::vector<std::size_t> begin(n_placed + 1, 0);
                std::vector<Optimal_rep> partners;
                std::vector<unsigned char> masks;
                for (std::size_t i = 0; i < n_placed; ++i) {
                    for (const auto &[q, mask] : relations[i]) {
                        partners.push_back(q);
                        masks.push_back(mask);
                    }
                    begin[i + 1] = partners.size();
                }
                C_opti.set_relations(std::move(begin), std::move(partners), std::move(masks));
            }

            // bonds: one entry per pair of classes, in either order, looked up in the loader for the first
            // bond of the pair (index of the entry, without parameters)
            std::map<std::array<unsigned, 2>, std::pair<unsigned, bool>> bond_parameters_map;

            for (auto it_b = C.bonds_begin(); it_b != C.bonds_end(); it_b++) {
                auto b = *it_b;
                std::array<unsigned, 2> positions, classes;
                read_tuple(b, positions, classes);

                typename Covalent_structure::Bond_rep bond_rep;
                bond_rep.atom_1 = std::min(positions[0], positions[1]);
                bond_rep.atom_2 = std::max(positions[0], positions[1]);

                auto f = bond_parameters_map.find(classes);
                if (f == bond_parameters_map.end()) {
                    const auto k = Base::get_bond_length_force_constant(C, b);
                    P.m_equilibrium_bond_lengths.push_back(Base::get_equilibrium_bond_length(C, b));
                    P.m_bond_length_force_constants.push_back(k);
                    f = bond_parameters_map.emplace(classes, std::make_pair(unsigned(P.m_equilibrium_bond_lengths.size() - 1), Unit_system_traits::value(k) == 0)).first;
                    bond_parameters_map.emplace(std::array<unsigned, 2>{classes[1], classes[0]}, f->second);
                }
                if (f->second.second)
                    ++missing_bonds;
                bond_rep.parameter_index = f->second.first;

                typename Covalent_structure::Bond_rep bond_mirror_rep = bond_rep;
                std::swap(bond_mirror_rep.atom_1, bond_mirror_rep.atom_2);

                C_opti.get_bonds().push_back(bond_rep);
                C_opti.get_particles_to_bond_map().insert(std::make_pair(key(std::array<unsigned, 2>{bond_rep.atom_1, bond_rep.atom_2}), bond_rep));
                C_opti.get_particles_to_bond_map().insert(std::make_pair(key(std::array<unsigned, 2>{bond_rep.atom_2, bond_rep.atom_1}), bond_mirror_rep));
            }

            // incident bonds
            C_opti.get_incident_bonds().resize(n);
            for (auto it_b = C_opti.bonds_begin(); it_b != C_opti.bonds_end(); it_b++) {
                auto b = *it_b;
                C_opti.get_incident_bonds()[b.atom_1].push_back(b);
                std::swap(b.atom_1, b.atom_2);
                C_opti.get_incident_bonds()[b.atom_1].push_back(b);
            }

            // bond angles: one entry per triple of classes, in either order (index, without parameters)
            std::map<std::array<unsigned, 3>, std::pair<unsigned, bool>> bond_angle_parameters_map;

            for (auto it_b = C.bond_angles_begin(); it_b != C.bond_angles_end(); it_b++) {
                auto b = *it_b;
                std::array<unsigned, 3> positions, classes;
                read_tuple(b, positions, classes);

                auto f = bond_angle_parameters_map.find(classes);
                if (f == bond_angle_parameters_map.end()) {
                    const auto k = Base::get_bond_angle_force_constant(C, b);
                    P.m_equilibrium_bond_angles.push_back(Base::get_equilibrium_bond_angle(C, b));
                    P.m_bond_angle_force_constants.push_back(k);
                    P.m_Urey_Bradley_equilibrium_constants.push_back(Base::get_equilibrium_Urey_Bradley(C, b));
                    P.m_Urey_Bradley_force_constants.push_back(Base::get_Urey_Bradley_force_constant(C, b));
                    f = bond_angle_parameters_map.emplace(classes, std::make_pair(unsigned(P.m_equilibrium_bond_angles.size() - 1), Unit_system_traits::value(k) == 0)).first;
                    bond_angle_parameters_map.emplace(std::array<unsigned, 3>{classes[2], classes[1], classes[0]}, f->second);
                }
                if (f->second.second)
                    ++missing_angles;

                typename Covalent_structure::Bond_angle_rep angle_rep, angle_mirror_rep;
                angle_rep.atom_1 = angle_mirror_rep.atom_3 = positions[0];
                angle_rep.atom_2 = angle_mirror_rep.atom_2 = positions[1];
                angle_rep.atom_3 = angle_mirror_rep.atom_1 = positions[2];
                angle_rep.parameter_index = angle_mirror_rep.parameter_index = f->second.first;

                C_opti.get_bond_angles().push_back(angle_rep);
                C_opti.get_bonds_to_bond_angle_map().insert(std::make_pair(key(positions), angle_rep));
                C_opti.get_bonds_to_bond_angle_map().insert(std::make_pair(key(std::array<unsigned, 3>{positions[2], positions[1], positions[0]}), angle_mirror_rep));
            }

            // proper dihedrals: the terms of each quadruple of classes, in this order, are consecutive (index
            // of the first term, number of terms). Each dihedral is visited once, in the order of the structure.
            std::map<std::array<unsigned, 4>, std::pair<unsigned, unsigned>> torsion_angle_parameters_map;

            for (auto it_b = C.dihedral_angles_begin(); it_b != C.dihedral_angles_end(); it_b++) {
                auto b = *it_b;
                std::array<unsigned, 4> positions, classes;
                read_tuple(b, positions, classes);

                auto f = torsion_angle_parameters_map.find(classes);
                if (f == torsion_angle_parameters_map.end()) {
                    const unsigned number_of_periods = Base::get_torsion_angle_number_of_periods(C, b);
                    f = torsion_angle_parameters_map.emplace(classes, std::make_pair(unsigned(P.m_torsion_angle_parameters.size()), number_of_periods)).first;
                    for (unsigned i = 0; i < number_of_periods; i++)
                        P.m_torsion_angle_parameters.push_back(Base::get_torsion_angle_parameters(C, b, i));
                }
                // BLN: the dihedrals take the coefficients of their secondary structure, not periodic terms
                if (f->second.second == 0 && Base::s_dihedral_coefficients.empty())
                    ++missing_torsions;

                C_opti.get_proper_angles().push_back(torsion_rep(positions, f->second.first, f->second.second));
                C_opti.get_bonds_to_proper_angle_map().insert(std::make_pair(key(positions), C_opti.get_proper_angles().back()));
                // and in the other direction, as the bonds and angles, so that get_torsion_angle_rep finds the
                // dihedral from either end (bug B28): the dihedral d-c-b-a has the angle and the parameters of a-b-c-d
                const std::array<unsigned, 4> mirror = {positions[3], positions[2], positions[1], positions[0]};
                C_opti.get_bonds_to_proper_angle_map().insert(std::make_pair(key(mirror), torsion_rep(mirror, f->second.first, f->second.second)));
            }

            // improper dihedrals: created from the force field, as OpenMM does (Base::for_each_improper; the
            // improper constraints of C are not used). Each improper of the file has one entry: its periodic
            // terms, consecutive (index of the first one, number of terms), or its harmonic term (index, 0 terms).
            std::map<const typename Base::Improper_definition *, std::pair<unsigned, unsigned>> improper_angle_parameters_map;

            Base::for_each_improper(C, [&](const std::array<Base_rep, 4> &particles, const typename Base::Improper_definition &improper) {
                // As OpenMM, no periodic improper whose force constants are all 0 (ff19SB has some)
                if (!improper.periodic_terms.empty() &&
                    std::all_of(improper.periodic_terms.begin(), improper.periodic_terms.end(), [](const auto &term) { return Unit_system_traits::value(term.second.k) == 0; }))
                    return;
                std::array<unsigned, 4> positions;
                for (std::size_t i = 0; i < 4; i++)
                    positions[i] = C.get_particle_linearPosition(particles[i]);

                auto f = improper_angle_parameters_map.find(&improper);
                if (f == improper_angle_parameters_map.end()) {
                    if (improper.periodic_terms.empty()) {
                        f = improper_angle_parameters_map.emplace(&improper, std::make_pair(unsigned(P.m_improper_angle_parameters.size()), 0u)).first;
                        P.m_improper_angle_parameters.push_back({1, improper.harmonic.value, improper.harmonic.k});
                    } else {
                        f = improper_angle_parameters_map.emplace(&improper, std::make_pair(unsigned(P.m_improper_periodic_parameters.size()), unsigned(improper.periodic_terms.size()))).first;
                        for (const auto &[periodicity, term] : improper.periodic_terms)
                            P.m_improper_periodic_parameters.push_back({periodicity, term.phase, term.k});
                    }
                }

                C_opti.get_improper_angles().push_back(torsion_rep(positions, f->second.first, f->second.second));
                C_opti.get_bonds_to_improper_angle_map().insert(std::make_pair(key(positions), C_opti.get_improper_angles().back()));
            });

            // CMAP pairs of dihedrals: created from the force field, as OpenMM does (Base::for_each_cmap_pair),
            // with the grids of the force field
            for (const typename Base::Cmap_grid &grid : Base::s_cmap_grids) {
                P.m_cmap_grid_sizes.push_back(grid.size);
                P.m_cmap_grid_coefficients.push_back(grid.coefficients);
            }
            Base::for_each_cmap_pair(C, [&](const std::array<Base_rep, 5> &particles, const typename Base::Cmap_definition &cmap) {
                typename Covalent_structure::Parameters::Cmap_pair pair;
                for (std::size_t i = 0; i < 5; i++)
                    pair.atoms[i] = C.get_particle_linearPosition(particles[i]);
                pair.grid = cmap.grid;
                P.m_cmap_pairs.push_back(pair);
            });

            // Secondary structure in linear structure (BLN case): each particle has a type, which has its coefficients
            if (!Base::s_dihedral_coefficients.empty()) {
                if (Base::s_secondary_structure.size() < n)
                    throw std::runtime_error("Build_structure_parameters: the secondary structure of the force field has " + std::to_string(Base::s_secondary_structure.size()) + " particles, the structure " + std::to_string(n));
                for (unsigned type : Base::s_secondary_structure)
                    if (type >= Base::s_dihedral_coefficients.size())
                        throw std::runtime_error("Build_structure_parameters: secondary structure type " + std::to_string(type) + " without dihedral coefficients");
            }
            P.m_secondary_structure = Base::s_secondary_structure;
            P.m_dihedral_coefficients.resize(4 * Base::s_dihedral_coefficients.size(), 0);
            for (std::size_t i = 0; i < Base::s_dihedral_coefficients.size(); i++)
                for (std::size_t j = 0; j < 4; j++)
                    P.m_dihedral_coefficients[4 * i + j] = Base::s_dihedral_coefficients[i][j];

            // Get connected components, i.e molecules.
            std::vector<Base_rep> mols;
            C.get_molecules(std::back_inserter(mols));
            C_opti.get_molecule_vec().resize(n, 0);
            for (std::size_t i = 0; i < mols.size(); i++) {
                // Only the placed (embedded) particles have a position: the others are skipped (bug B29)
                std::vector<Base_rep> mol;
                C.get_particles_in_molecule(mols[i], std::back_inserter(mol));
                int representative = C.get_particle_linearPosition(mols[i]);
                for (std::size_t j = 0; j < mol.size() && representative < 0; j++)
                    representative = C.get_particle_linearPosition(mol[j]);
                if (representative < 0)
                    continue;
                C_opti.get_molecules_vec().push_back(representative);
                for (std::size_t j = 0; j < mol.size(); j++)
                    if (C.get_particle_linearPosition(mol[j]) >= 0)
                        C_opti.get_molecule_vec()[C.get_particle_linearPosition(mol[j])] = representative;
            }

            // Lennard-Jones constants of each pair of types (non-bonded parameters indices a, b): from the
            // sigmas and epsilons of the types (mixing rules), or the constants the force field gives per
            // pair of types (BLN), read in the loader for a particle of each type. The 1-4 pairs: from the
            // sigmas and epsilons of the 1-4 pairs if the force field gives them (CHARMM), else the same.
            // The NBFIX pairs of classes (CHARMM) replace both.
            {
                typedef typename Covalent_structure::Parameters Tables;
                const std::size_t T = particle_parameters_map.size();
                const bool per_pair = !Base::s_Lennard_Jones_attractive_constants.empty() || !Base::s_Lennard_Jones_repulsive_constants.empty();
                P.m_number_of_types = T;
                if (per_pair || !P.m_sigma_constants.empty()) {
                    P.m_pair_constants.resize(T * T);
                    // the constants of the types, whatever the relation of the particles read
                    const bool ignore_1_3_interactions = Base::s_ignore_1_3_interactions;
                    Base::s_ignore_1_3_interactions = false;
                    for (std::size_t a = 0; a < T; a++)
                        for (std::size_t b = 0; b < T; b++) {
                            typename Tables::Pair_constants &c = P.m_pair_constants[a * T + b];
                            c.epsilon = 1. * Unit_system_traits::energy_unit / Unit_system_traits::amount_unit;
                            if (!P.m_Lennard_Jones_epsilon_constants.empty())
                                c.epsilon = Tables::epsilon_constant(P.m_Lennard_Jones_epsilon_constants[b], P.m_Lennard_Jones_epsilon_constants[a]);
                            if (per_pair) {
                                c.attractive = Base::get_Lennard_Jones_attractive_constant(C, type_particles[a], type_particles[b]);
                                c.repulsive = Base::get_Lennard_Jones_repulsive_constant(C, type_particles[a], type_particles[b]);
                            } else {
                                c.attractive = Tables::attractive_constant(P.m_sigma_constants[a], P.m_sigma_constants[b]);
                                c.repulsive = Tables::repulsive_constant(P.m_sigma_constants[a], P.m_sigma_constants[b]);
                            }
                            c.epsilon14 = c.epsilon;
                            c.repulsive14 = c.repulsive;
                            c.attractive14 = c.attractive;
                            if (!P.m_sigma14_constants.empty()) {
                                c.epsilon14 = Tables::epsilon_constant(P.m_Lennard_Jones_epsilon14_constants[b], P.m_Lennard_Jones_epsilon14_constants[a]);
                                c.attractive14 = Tables::attractive_constant(P.m_sigma14_constants[a], P.m_sigma14_constants[b]);
                                c.repulsive14 = Tables::repulsive_constant(P.m_sigma14_constants[a], P.m_sigma14_constants[b]);
                            }
                            if (!Base::s_Lennard_Jones_pair_fixes.empty()) {
                                const auto *fix = Base::get_Lennard_Jones_pair_fix(Base::s_index_to_type[type_index(type_particles[a])], Base::s_index_to_type[type_index(type_particles[b])]);
                                if (fix != NULL) {
                                    c.epsilon = c.epsilon14 = fix->second;
                                    c.attractive = c.attractive14 = Tables::attractive_constant(fix->first, fix->first);
                                    c.repulsive = c.repulsive14 = Tables::repulsive_constant(fix->first, fix->first);
                                }
                            }
                        }
                    Base::s_ignore_1_3_interactions = ignore_1_3_interactions;
                }
            }

            // Bug B7: a structure the force field does not cover has no energy (it would be wrong)
            if (!unknown_types.empty() || missing_bonds + missing_angles + missing_torsions + missing_non_bonded > 0) {
                std::ostringstream message;
                message << "Build_structure_parameters: the force field does not cover this structure:";
                if (!unknown_types.empty()) {
                    message << " " << unknown_types.size() << " particle name(s) without type (";
                    std::size_t i = 0;
                    for (auto it = unknown_types.begin(); it != unknown_types.end() && i < 5; ++it, ++i)
                        message << (i ? ", " : "") << *it;
                    message << (unknown_types.size() > 5 ? ", ...)" : ")") << ";";
                }
                if (missing_non_bonded > 0)
                    message << " " << missing_non_bonded << " non-bonded parameter(s) (sigma, epsilon or charge) missing for the types of the structure;";
                message << " " << missing_bonds << " bond(s), " << missing_angles << " angle(s) and " << missing_torsions << " dihedral(s) without parameters";
                throw std::runtime_error(message.str());
            }

            // Bug B29: particles of the residue templates without an atom in the file (typically
            // missing hydrogens) have no position. They are left out of the energy, which is then
            // that of an incomplete structure.
            if (C.get_number_of_particles() != n) {
                std::ostringstream message;
                message << "Build_structure_parameters: " << C.get_number_of_particles() - n << " of the "
                        << C.get_number_of_particles() << " particles have no atom in the file (";
                std::size_t i = 0;
                auto vertices = boost::vertices(C.get_graph());
                for (auto it = vertices.first; it != vertices.second && i < 5; ++it)
                    if (C.get_particle_linearPosition(*it) < 0)
                        message << (i++ ? ", " : "") << particle_name(C, *it);
                message << (C.get_number_of_particles() - n > 5 ? ", ...)" : ")")
                        << ": they are left out, and the energy is that of an incomplete structure";
                std::cerr << message.str() << std::endl;
            }
        }

    private:
        //! The name of a particle, as the force field names it (residue-atom)
        static std::string particle_name(const CovalentStructureBase &C, Base_rep p) {
            std::ostringstream oss;
            typename SBL::CSB::T_Particle_info_traits<Particle_info>::Printer()(oss, C.get_graph()[p]);
            return oss.str();
        }

        static typename Covalent_structure::Torsion_angle_rep torsion_rep(const std::array<unsigned, 4> &positions, unsigned parameter_index, unsigned number_of_periods) {
            typename Covalent_structure::Torsion_angle_rep rep;
            rep.atom_1 = positions[0];
            rep.atom_2 = positions[1];
            rep.atom_3 = positions[2];
            rep.atom_4 = positions[3];
            rep.parameter_index = parameter_index;
            rep.number_of_periods = number_of_periods;
            return rep;
        }
    }; // end class T_Molecular_covalent_structure_FF_parameterized_builder

} // end namespace SBL::CSB

#endif // _SBL_CSB_MOLECULAR_COVALENT_STRUCTURE_FF_PARAMETERIZED_BUILDER_HPP_
