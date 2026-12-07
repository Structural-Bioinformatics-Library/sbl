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
#ifndef _SBL_CSB_MOLECULAR_POTENTIAL_ENERGY_VISITORS_HPP_
#define _SBL_CSB_MOLECULAR_POTENTIAL_ENERGY_VISITORS_HPP_

/**
   \file Molecular_potential_energy_visitors.hpp
   \brief Visitors of the tuples of particles (bonds, angles, pairs...) of covalent structures.
   \author Frederic Cazals and Tom Dreyfus and Nelson Feyeux
   \details
   <b>Namespace</b>: SBL::CSB\n

   A visitor calls a term on each tuple of particles of a vector of covalent structures
   covalent_structures, the structure covalent_structures[k] being in the conformation
   conformations[k]: see the concept PotentialEnergyVisitor.
   A visitor is an object: its settings (a threshold, two residues...) are members, set at its
   construction or between two visits, and the contributions keep their visitor.
*/

#include <SBL/CSB/Conformation_traits.hpp>
#include <SBL/GT/Fixed_radius_near_neighbors.hpp>
#include <SBL/GT/Fixed_radius_near_neighbors_grid.hpp>

#include <cassert>
#include <cstddef>
#include <iterator>
#include <utility>
#include <vector>

namespace SBL::CSB {

    //! A particle of the structure k: the pair (k, Particle_rep).
    template <class CovalentStructure>
    using T_Particle_handle = std::pair<unsigned, typename CovalentStructure::Particle_rep>;

    //! A pair of particles, possibly of distinct structures.
    template <class CovalentStructure>
    using T_Particle_handles_pair = std::pair<T_Particle_handle<CovalentStructure>, T_Particle_handle<CovalentStructure>>;

    /**
       \brief Squared distance between two particles, possibly of distinct structures.

       \details A particle is given by its handle, the pair (index k of its structure,
       Particle_rep), the structure covalent_structures[k] being in the conformation
       conformations[k].
    */
    template <class ConformationType, class CovalentStructure, class ParticleHandle>
    inline auto get_particles_squared_distance(const std::vector<ConformationType> &conformations, const std::vector<CovalentStructure> &covalent_structures,
                                               const ParticleHandle &first_particle, const ParticleHandle &second_particle) {
        const auto &first_structure = covalent_structures[first_particle.first];
        const auto &second_structure = covalent_structures[second_particle.first];
        const auto &first_conformation = conformations[first_particle.first];
        const auto &second_conformation = conformations[second_particle.first];
        auto dx = second_structure.get_x(second_conformation, second_particle.second) - first_structure.get_x(first_conformation, first_particle.second);
        auto dy = second_structure.get_y(second_conformation, second_particle.second) - first_structure.get_y(first_conformation, first_particle.second);
        auto dz = second_structure.get_z(second_conformation, second_particle.second) - first_structure.get_z(first_conformation, first_particle.second);
        return dx * dx + dy * dy + dz * dz;
    }

    /**
       \brief What a visitor must provide: the const member function
       for_each(conformations, covalent_structures, term, out), which calls
       term(conformations, covalent_structures, tuple, out) on each tuple of particles of the
       structures, covalent_structures[k] being in the conformation conformations[k].

       \details The contributions to the energy and to its gradient require it. An energy term adds
       the energy of the tuple to out (an energy), a gradient term adds its gradient to out (one
       gradient per structure). A tuple of the structure k carries k: (k, bond), (k, angle)..., or
       a pair of particle handles ((k, p), (l, q)).
    */
    template <class Visitor, class ConformationType, class CovalentStructure>
    concept PotentialEnergyVisitor = requires(const Visitor &visitor, const std::vector<ConformationType> &conformations, const std::vector<CovalentStructure> &covalent_structures, double &out) {
        visitor.for_each(conformations, covalent_structures, [](const std::vector<ConformationType> &, const std::vector<CovalentStructure> &, const auto &, double &) {}, out);
    };

    /**
       \brief Visitor of the tuples of one kind (bonds, angles...) of each structure.

       \details The tuple t of the structure k is given as (k, t). The tuples of a structure S
       run from (S.*Begin)(true) to (S.*End)(true), true meaning embedded particles only.

       \tparam CovalentStructure The type of the input covalent structure\, as defined in the package \sbl_ref_package{Molecular_covalent_structure}
       \tparam Begin The member function giving the first tuple, such as &CovalentStructure::bonds_begin
       \tparam End The member function giving the end of the tuples, such as &CovalentStructure::bonds_end
    */
    template <class CovalentStructure, auto Begin, auto End>
    class T_Bonded_tuples_visitor {
    public:
        //! Calls term(conformations, covalent_structures, (k, tuple), out) on each tuple of each structure k.
        template <class ConformationType, class Term, class Output>
        void for_each(const std::vector<ConformationType> &conformations, const std::vector<CovalentStructure> &covalent_structures, const Term &term, Output &out) const {
            for (unsigned structure_index = 0; structure_index < covalent_structures.size(); ++structure_index) {
                const CovalentStructure &covalent_structure = covalent_structures[structure_index];
                for (auto tuple = (covalent_structure.*Begin)(true); tuple != (covalent_structure.*End)(true); ++tuple)
                    term(conformations, covalent_structures, std::make_pair(structure_index, *tuple), out);
            }
        }
    };

    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Bonded_particles_visitor,

       Visits the bonds of the covalent structures.,

       \details Visits the bonds of each structure: a bond of the structure k is given as (k\, bond).

       \tparam CovalentStructure The type of the input covalent structure\, as defined in the package \sbl_ref_package{Molecular_covalent_structure}

       }
    */
    template <class CovalentStructure>
    class T_Bonded_particles_visitor : public T_Bonded_tuples_visitor<CovalentStructure, &CovalentStructure::bonds_begin, &CovalentStructure::bonds_end> {};

    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Bond_angles_visitor,

       Visits the bond angles of the covalent structures.,

       \details Visits the bond angles of each structure: an angle of the structure k is given as (k\, angle).

       \tparam CovalentStructure The type of the input covalent structure\, as defined in the package \sbl_ref_package{Molecular_covalent_structure}

       }
    */
    template <class CovalentStructure>
    class T_Bond_angles_visitor : public T_Bonded_tuples_visitor<CovalentStructure, &CovalentStructure::bond_angles_begin, &CovalentStructure::bond_angles_end> {};

    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Dihedral_angles_visitor,

       Visits the dihedral angles of the covalent structures.,

       \details Visits the dihedral angles of each structure: a dihedral angle of the structure k is given as (k\, angle).

       \tparam CovalentStructure The type of the input covalent structure\, as defined in the package \sbl_ref_package{Molecular_covalent_structure}

       }
    */
    template <class CovalentStructure>
    class T_Dihedral_angles_visitor : public T_Bonded_tuples_visitor<CovalentStructure, &CovalentStructure::dihedral_angles_begin, &CovalentStructure::dihedral_angles_end> {};

    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Improper_angles_visitor,

       Visits the improper angles of the covalent structures.,

       \details Visits the improper angles of each structure: an improper angle of the structure k is given as (k\, angle).

       \tparam CovalentStructure The type of the input covalent structure\, as defined in the package \sbl_ref_package{Molecular_covalent_structure}

       }
    */
    template <class CovalentStructure>
    class T_Improper_angles_visitor : public T_Bonded_tuples_visitor<CovalentStructure, &CovalentStructure::improper_angles_begin, &CovalentStructure::improper_angles_end> {};

    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Cmap_pairs_visitor,

       Visits the CMAP pairs of dihedral angles of the covalent structures.,

       \details Visits the CMAP pairs of each structure: a pair of the structure k is given as (k\, pair)\,
       pair having the positions of its five particles and the index of its grid. The pairs are those
       that T_Molecular_covalent_structure_FF_parameterized_builder creates from the force field: the structure is a
       T_Molecular_covalent_structure_FF_parameterized.

       \tparam CovalentStructure The type of the input covalent structure.
       }
    */
    template <class CovalentStructure>
    class T_Cmap_pairs_visitor : public T_Bonded_tuples_visitor<CovalentStructure, &CovalentStructure::cmap_pairs_begin, &CovalentStructure::cmap_pairs_end> {};

    /**
       \sbl_add_package_main_class{Molecular_potential_energy, T_Unbonded_particles_visitor,
       Visits all distinct pairs of particles.,

       \details Visits the pairs of particles of all the structures: the pairs of particles of
       a same structure that are not bonded\, and all the pairs of particles of distinct
       structures (never bonded). A particle is given by its handle\, the pair (index of its
       structure\, Particle_rep). The pairs (k\, l) of structures come in the order (0\, 0)\, (0\, 1)\,
       ...\, (1\, 1)\, (1\, 2)\, ...; within a structure\, the pairs (p\, q) with p before q.

       \tparam CovalentStructure The type of the input covalent structure\, as defined in the package \sbl_ref_package{Molecular_covalent_structure}

       \tparam WithinStructures Whether the pairs of a same structure are visited (default)\, or
       only the pairs of particles of distinct structures.

       }
    */
    template <class CovalentStructure, bool WithinStructures = true>
    class T_Unbonded_particles_visitor {
    public:
        using Particle_handle = T_Particle_handle<CovalentStructure>;
        using Particle_handles_pair = T_Particle_handles_pair<CovalentStructure>;

        //! Calls term(conformations, covalent_structures, ((k, p), (l, q)), out) on each pair of particles.
        template <class ConformationType, class Term, class Output>
        void for_each(const std::vector<ConformationType> &conformations, const std::vector<CovalentStructure> &covalent_structures, const Term &term, Output &out) const {
            for (unsigned first_index = 0; first_index < covalent_structures.size(); ++first_index) {
                const CovalentStructure &first_structure = covalent_structures[first_index];
                // The pairs of the structure first_index
                if constexpr (WithinStructures)
                    for (auto first_particle = first_structure.particles_begin(); first_particle != first_structure.particles_end(); ++first_particle)
                        for (auto second_particle = std::next(first_particle); second_particle != first_structure.particles_end(); ++second_particle)
                            if (!first_structure.are_1_2(*second_particle, *first_particle))
                                term(conformations, covalent_structures,
                                     Particle_handles_pair(Particle_handle(first_index, *first_particle), Particle_handle(first_index, *second_particle)), out);
                // The pairs between the structures first_index and second_index
                for (unsigned second_index = first_index + 1; second_index < covalent_structures.size(); ++second_index) {
                    const CovalentStructure &second_structure = covalent_structures[second_index];
                    for (auto first_particle = first_structure.particles_begin(); first_particle != first_structure.particles_end(); ++first_particle)
                        for (auto second_particle = second_structure.particles_begin(); second_particle != second_structure.particles_end(); ++second_particle)
                            term(conformations, covalent_structures,
                                 Particle_handles_pair(Particle_handle(first_index, *first_particle), Particle_handle(second_index, *second_particle)), out);
                }
            }
        }

    }; // end class T_Unbonded_particles_visitor

    
    /**
       \sbl_add_package_main_class{Molecular_potential_energy, T_Unbonded_particles_with_threshold_visitor,
       Visits the distinct pairs of particles closer than a threshold.,

       \details Visits the pairs of particles of T_Unbonded_particles_visitor closer than a
       threshold distance\, a member set at the construction or by set_threshold: all of them if it
       is 0.

       The pairs closer than the threshold are found by a fixed-radius near neighbors finder
       (package \sbl_ref_package{Fixed_radius_near_neighbors})\, in O(n) with the default grid
       instead of O(n^2): at each visit\, the particles of all the structures are numbered
       structure after structure\, and the finder is queried on their positions in the
       conformations. The pairs come in the order of the finder\, not in that of
       T_Unbonded_particles_visitor.

       The finder is a mutable member: the grid holds no data\, but a finder with a state (a Verlet
       list) is updated at each visit\, and a visitor with such a finder must not be shared by
       several threads. A Verlet list refers to the particles by their numbers: if the structures
       change but keep the same number of particles\, invalidate it (get_near_neighbors()).

       \tparam CovalentStructure The type of the input covalent structure\, as defined in the package \sbl_ref_package{Molecular_covalent_structure}

       \tparam ConformationType Representation of a geometric conformation

       \tparam WithinStructures Whether the pairs of a same structure are visited (default)\, or
       only the pairs of particles of distinct structures\, as for T_Unbonded_particles_visitor.

       \tparam NearNeighbors Model of the concept SBL::GT::FixedRadiusNearNeighbors (T_Fixed_radius_near_neighbors_grid by default)

       }
    */
    template <class CovalentStructure, class ConformationType, bool WithinStructures = true,
              class NearNeighbors = SBL::GT::T_Fixed_radius_near_neighbors_grid<typename T_Conformation_traits<ConformationType>::FT>>
        requires SBL::GT::FixedRadiusNearNeighbors<NearNeighbors, typename T_Conformation_traits<ConformationType>::FT>
    class T_Unbonded_particles_with_threshold_visitor {
    public:
        using FT = typename T_Conformation_traits<ConformationType>::FT;
        using Particle_handle = T_Particle_handle<CovalentStructure>;
        using Particle_handles_pair = T_Particle_handles_pair<CovalentStructure>;
        using Near_neighbors = NearNeighbors;

    private:
        FT m_threshold;
        mutable Near_neighbors m_near_neighbors;

    public:
        //! The threshold is a distance (in the length unit of the conformations); 0 (default) visits all the pairs.
        explicit T_Unbonded_particles_with_threshold_visitor(const FT &threshold = 0, const Near_neighbors &near_neighbors = Near_neighbors())
            : m_threshold(threshold), m_near_neighbors(near_neighbors) {}

        void set_threshold(const FT &threshold) {
            m_threshold = threshold;
        }

        const FT &get_threshold() const {
            return m_threshold;
        }

        //! The finder, for instance to invalidate a Verlet list when the structures change.
        const Near_neighbors &get_near_neighbors() const {
            return m_near_neighbors;
        }
        Near_neighbors &get_near_neighbors() {
            return m_near_neighbors;
        }

        //! Calls term(conformations, covalent_structures, pair, out) on each pair of particles closer than the threshold.
        template <class Term, class Output>
        void for_each(const std::vector<ConformationType> &conformations, const std::vector<CovalentStructure> &covalent_structures, const Term &term, Output &out) const {
            if (m_threshold <= 0)
                return T_Unbonded_particles_visitor<CovalentStructure, WithinStructures>().for_each(conformations, covalent_structures, term, out);
            // The particles of all the structures, structure after structure: the particle i is particles[i]
            std::vector<Particle_handle> particles;
            for (unsigned structure_index = 0; structure_index < covalent_structures.size(); ++structure_index) {
                const CovalentStructure &covalent_structure = covalent_structures[structure_index];
                for (auto particle = covalent_structure.particles_begin(); particle != covalent_structure.particles_end(); ++particle)
                    particles.emplace_back(structure_index, *particle);
            }
            auto point_at = [&](std::size_t i) {
                const auto &[structure_index, particle] = particles[i];
                const CovalentStructure &covalent_structure = covalent_structures[structure_index];
                const ConformationType &conformation = conformations[structure_index];
                return SBL::GT::T_Point_xyz<FT>{covalent_structure.get_x(conformation, particle), covalent_structure.get_y(conformation, particle), covalent_structure.get_z(conformation, particle)};
            };
            // The pairs closer than the threshold, but the bonded ones (and those of a same structure if not
            // WithinStructures)
            auto visit_pair = [&](unsigned i, unsigned j, FT) {
                const Particle_handle &first_particle = particles[i], &second_particle = particles[j];
                if (first_particle.first != second_particle.first ||
                    (WithinStructures && !covalent_structures[first_particle.first].are_1_2(second_particle.second, first_particle.second)))
                    term(conformations, covalent_structures, Particle_handles_pair(first_particle, second_particle), out);
            };
            m_near_neighbors.for_each_pair(particles.size(), m_threshold, point_at, visit_pair);
        }

    }; // end class T_Unbonded_particles_with_threshold_visitor

    /**
       \sbl_add_package_main_class{Molecular_potential_energy, T_Residue_pair_particles_visitor,
       Visits the pairs of particles of two residues.,

       \details Visits the pairs (p\, q)\, p an atom of a first residue of a first chain\, q an atom
       of a second residue of a second chain\, set at the construction or by set_residues. The
       particles of the first chain are those of the structure covalent_structures[k]\, those of
       the second chain those of covalent_structures[l]: p is given as (k\, p)\, q as (l\, q). If
       k = l\, the two residues must be distinct\, and the bonded pairs are skipped. The particles of
       the two residues are looked up once\, by set_residues: the chains need not outlive it\, but
       set_residues must be called again if their atoms change.

       \tparam CovalentStructure The type of the input covalent structure\, as defined in the package \sbl_ref_package{Molecular_covalent_structure}

       \tparam PolypeptideChain The type of the chains\, as defined in the package \sbl_ref_package{Protein_representation}

       }
    */
    template <class CovalentStructure, class PolypeptideChain>
    class T_Residue_pair_particles_visitor {
    public:
        using Particle_handle = T_Particle_handle<CovalentStructure>;
        using Particle_handles_pair = T_Particle_handles_pair<CovalentStructure>;
        using Residue = typename PolypeptideChain::Residue;

    private:
        using Particle_rep = typename CovalentStructure::Particle_rep;

        // The particles of the two residues, looked up once by set_residues: going from an atom
        // to its particle costs two std::map lookups, too slow for each pair
        std::vector<Particle_rep> m_first_particles;
        std::vector<Particle_rep> m_second_particles;
        unsigned m_first_structure_index = 0;
        unsigned m_second_structure_index = 1;

        static void collect_particles(const PolypeptideChain &chain, const Residue &residue, std::vector<Particle_rep> &particles) {
            particles.clear();
            for (auto atom = chain.atoms_begin(residue); atom != chain.atoms_end(residue); ++atom)
                particles.push_back(chain.get_covalent_structure().get_particle_linearPosition(chain.get_particle_rep(*atom)));
        }

    public:
        //! No residues: visits nothing until set_residues.
        T_Residue_pair_particles_visitor() = default;

        T_Residue_pair_particles_visitor(const PolypeptideChain &first_chain, const Residue &first_residue,
                                         const PolypeptideChain &second_chain, const Residue &second_residue,
                                         unsigned first_structure_index = 0, unsigned second_structure_index = 1) {
            this->set_residues(first_chain, first_residue, second_chain, second_residue, first_structure_index, second_structure_index);
        }

        //! The residues whose pairs of particles are visited: first_residue of first_chain (structure
        //! covalent_structures[first_structure_index]) and second_residue of second_chain (structure
        //! covalent_structures[second_structure_index]), distinct if the two structures are the same.
        void set_residues(const PolypeptideChain &first_chain, const Residue &first_residue,
                          const PolypeptideChain &second_chain, const Residue &second_residue,
                          unsigned first_structure_index = 0, unsigned second_structure_index = 1) {
            assert(!(first_structure_index == second_structure_index && &first_residue == &second_residue));
            collect_particles(first_chain, first_residue, m_first_particles);
            collect_particles(second_chain, second_residue, m_second_particles);
            m_first_structure_index = first_structure_index;
            m_second_structure_index = second_structure_index;
        }

        //! Calls term(conformations, covalent_structures, ((k, p), (l, q)), out) on each pair of particles of the two residues.
        template <class ConformationType, class Term, class Output>
        void for_each(const std::vector<ConformationType> &conformations, const std::vector<CovalentStructure> &covalent_structures, const Term &term, Output &out) const {
            const unsigned first_index = m_first_structure_index, second_index = m_second_structure_index;
            const bool same_structure = first_index == second_index;
            for (const Particle_rep first_particle : m_first_particles)
                for (const Particle_rep second_particle : m_second_particles) {
                    if (same_structure && covalent_structures[first_index].are_1_2(first_particle, second_particle))
                        continue;
                    term(conformations, covalent_structures, Particle_handles_pair(Particle_handle(first_index, first_particle), Particle_handle(second_index, second_particle)), out);
                }
        }

    }; // end class T_Residue_pair_particles_visitor

} // namespace SBL::CSB

#endif // _SBL_CSB_MOLECULAR_POTENTIAL_ENERGY_VISITORS_HPP_
