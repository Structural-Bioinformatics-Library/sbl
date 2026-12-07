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
#ifndef _SBL_CSB_MOLECULAR_POTENTIAL_ENERGY_TERMS_HPP_
#define _SBL_CSB_MOLECULAR_POTENTIAL_ENERGY_TERMS_HPP_

/**
   \file Molecular_potential_energy_terms.hpp
   \brief Terms of the potential energy: the energy of one tuple of particles (a bond, an angle, a pair...).
   \author Frederic Cazals and Tom Dreyfus and Nelson Feyeux
   \details
   <b>Namespace</b>: SBL::CSB\n

   A term is called by a visitor on one tuple, as term(Cs, Ss, tuple, out) (see the concept
   PotentialEnergyVisitor): out is an energy, to which the term adds the energy of the tuple, or a
   T_Energy_and_gradients, to which it adds the energy and the gradient of the tuple, computed
   together. It defines the types Conformation, Covalent_structure, FT and Unit_system_traits;
   the conformations Cs and the covalent structures Ss are std::vector of them.
*/

#include <SBL/CSB/Molecular_primitive_internal_coordinates.hpp>
#include <SBL/CSB/Conformation_traits.hpp>
#include <SBL/CSB/Molecular_potential_energy_visitors.hpp>

#include <array>
#include <cmath>
#include <cstddef>
#include <iterator>
#include <numbers>
#include <tuple>
#include <utility>
#include <vector>

namespace SBL::CSB {

    /**
       \sbl_add_package_main_class{Molecular_potential_energy, T_Energy_and_gradients,

       What a term adds to when the gradient is asked: the energy\, and one gradient per structure.,

       \details gradients[k] holds the 3 derivatives of each particle of Ss[k]\, in the order of its conformation.
       A term is called as term(Cs\, Ss\, tuple\, out): out is an energy (energy only) or a
       T_Energy_and_gradients (energy and gradient\, computed together).

       \tparam UnitSystemTraits The unit system of the energy and of the gradients
       }
    */
    template <class UnitSystemTraits>
    struct T_Energy_and_gradients {
        using Molar_energy_quantity = typename UnitSystemTraits::Molar_energy_quantity;
        using Molar_energy_gradient_quantity = typename UnitSystemTraits::Molar_energy_gradient_quantity;
        using Molar_energy_gradients = std::vector<std::vector<Molar_energy_gradient_quantity>>;

        Molar_energy_quantity energy;
        Molar_energy_gradients &gradients;
    };

    //! Gives one gradient per structure, 3 derivatives per particle, all 0 (whatever gradients held).
    template <class CovalentStructure, class Molar_energy_gradients>
    void set_zero_gradients(const std::vector<CovalentStructure> &Ss, Molar_energy_gradients &gradients) {
        using Molar_energy_gradient_quantity = typename Molar_energy_gradients::value_type::value_type;
        gradients.resize(Ss.size());
        for (std::size_t k = 0; k < Ss.size(); k++)
            gradients[k].assign(3 * std::distance(Ss[k].particles_begin(), Ss[k].particles_end()), 0. * Molar_energy_gradient_quantity());
    }

    //! What a term adds to: the gradient too, or the energy only.
    template <class Output>
    concept WithGradients = requires(Output &out) { out.energy; out.gradients; };

    //! Adds the energy e to out, an energy or a T_Energy_and_gradients.
    template <class Output, class Energy>
    void add_energy(Output &out, const Energy &e) {
        if constexpr (WithGradients<Output>)
            out.energy += e;
        else
            out += e;
    }

    /**
       \brief The covalent structure a term reads: a T_Molecular_covalent_structure_FF_parameterized, which carries the
       force field parameters of its tuples of particles, built by T_Molecular_covalent_structure_FF_parameterized_builder.

       \details A covalent structure without parameters, such as MCS_HIT with the force field loader
       SBL::IO::T_Potential_energy_parameters_loader (the path of the former traits _default, which looked
       each parameter up by its particle types at each call), does not satisfy it.
    */
    template <class CovalentStructure>
    concept ParameterizedCovalentStructure = requires(const CovalentStructure &S, typename CovalentStructure::Particle_rep p, unsigned char relations) {
        typename CovalentStructure::Unit_system_traits;
        S.get_parameters();
        S.get_relations(p, p);
        S.get_Lennard_Jones_parameters(p, p, relations);
        S.get_Coulomb_parameters(p, p, relations);
    };

    /**
       \brief The types of a term: those a contribution reads (Conformation,
       Covalent_structure, FT, Unit_system_traits), and those of its tuples and energies.

       \details The terms derive from it. The names of a base that depends on template parameters
       are not found in the derived class: a term redeclares those it uses, using typename Base::X.
    */
    template <class ConformationType, class CovalentStructure>
    class T_Molecular_potential_energy_term_base {
        static_assert(ParameterizedCovalentStructure<CovalentStructure>,
                      "The terms read a T_Molecular_covalent_structure_FF_parameterized, built by T_Molecular_covalent_structure_FF_parameterized_builder from a "
                      "covalent structure and the force field loader T_Potential_energy_parameters_loader");

    public:
        using Conformation = ConformationType;
        using Covalent_structure = CovalentStructure;
        using Unit_system_traits = typename CovalentStructure::Unit_system_traits;
        using FT = typename T_Conformation_traits<Conformation>::FT;
        using Molar_energy_quantity = typename Unit_system_traits::Molar_energy_quantity;

        using Particle_rep = typename CovalentStructure::Particle_rep;
        using Bond_rep = typename CovalentStructure::Bond_rep;
        using Bond_angle_rep = typename CovalentStructure::Bond_angle_rep;
        using Torsion_angle_rep = typename CovalentStructure::Torsion_angle_rep;
        using Particle_handle = T_Particle_handle<CovalentStructure>;
        using Particle_handles_pair = T_Particle_handles_pair<CovalentStructure>;
    };

    /**
       \brief Adds factor * derivatives[3i + c] to the derivative along c of the i-th particle of
       particles, in the gradient of the structure S.

       \details derivatives are those of an internal coordinate (no unit), factor the derivative of the
       energy with respect to it, divided by a length.
    */
    template <class Gradient, class CovalentStructure, class FT, std::size_t N, class Factor>
    void add_particles_gradient(Gradient &gradient, const CovalentStructure &S, const std::array<typename CovalentStructure::Particle_rep, N> &particles,
                                const std::array<FT, 3 * N> &derivatives, const Factor &factor) {
        for (std::size_t i = 0; i < N; ++i) {
            const std::size_t position = 3 * S.get_particle_linearPosition(particles[i]);
            for (std::size_t c = 0; c < 3; ++c)
                gradient[position + c] += derivatives[3 * i + c] * factor;
        }
    }

    //! Same as add_particles_gradient for the two particles of a pair, possibly of distinct structures.
    template <class Gradients, class CovalentStructure, class ParticleHandlesPair, class FT, class Factor>
    void add_pair_gradient(Gradients &gradients, const std::vector<CovalentStructure> &Ss, const ParticleHandlesPair &p, const std::array<FT, 6> &derivatives, const Factor &factor) {
        const std::size_t first = 3 * Ss[p.first.first].get_particle_linearPosition(p.first.second);
        const std::size_t second = 3 * Ss[p.second.first].get_particle_linearPosition(p.second.second);
        for (std::size_t c = 0; c < 3; ++c) {
            gradients[p.first.first][first + c] += derivatives[c] * factor;
            gradients[p.second.first][second + c] += derivatives[3 + c] * factor;
        }
    }

    // Internal coordinates (distance, bond angle, torsion angle) and their derivatives with respect to
    // the cartesian coordinates of their particles, computed together: a term multiplies the
    // derivatives by the derivative of its energy with respect to the internal coordinate. With
    // Derivatives false, only the internal coordinate is computed (the derivatives are left to 0).

    namespace Molecular_potential_energy_detail {

        template <class FT>
        using Vector_3 = std::array<FT, 3>;

        template <class FT>
        FT dot(const Vector_3<FT> &a, const Vector_3<FT> &b) {
            return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
        }

        template <class FT>
        Vector_3<FT> cross(const Vector_3<FT> &a, const Vector_3<FT> &b) {
            return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
        }

        //! x a + y b
        template <class FT>
        Vector_3<FT> combine(const FT &x, const Vector_3<FT> &a, const FT &y, const Vector_3<FT> &b) {
            return {x * a[0] + y * b[0], x * a[1] + y * b[1], x * a[2] + y * b[2]};
        }

        //! The vector of a bond, from its first particle to its second: the convention of
        //! T_Molecular_primitive_internal_coordinates, whose angles are defined from these vectors.
        template <class Conformation, class CovalentStructure>
        Vector_3<typename T_Conformation_traits<Conformation>::FT> get_bond_vector(const Conformation &C, const CovalentStructure &S, const typename CovalentStructure::Bond_rep &bond) {
            const auto p = S.get_particles(bond);
            return {S.get_x(C, p.second) - S.get_x(C, p.first), S.get_y(C, p.second) - S.get_y(C, p.first), S.get_z(C, p.second) - S.get_z(C, p.first)};
        }

        //! Adds the derivative d with respect to the vector of the bond to the derivatives of its two
        //! particles (+d for its second particle, -d for its first), particles being those of the angle.
        template <class CovalentStructure, std::size_t N, class FT>
        void add_bond_vector_derivative(const CovalentStructure &S, const typename CovalentStructure::Bond_rep &bond,
                                        const std::array<typename CovalentStructure::Particle_rep, N> &particles, const Vector_3<FT> &d,
                                        std::array<FT, 3 * N> &derivatives) {
            const auto p = S.get_particles(bond);
            for (std::size_t i = 0; i < N; ++i) {
                const FT sign = particles[i] == p.second ? FT(1) : particles[i] == p.first ? FT(-1)
                                                                                           : FT(0);
                for (std::size_t c = 0; c < 3; ++c)
                    derivatives[3 * i + c] += sign * d[c];
            }
        }

    } // namespace Molecular_potential_energy_detail

    //! The three particles of a bond angle, in its order.
    template <class CovalentStructure>
    std::array<typename CovalentStructure::Particle_rep, 3> get_bond_angle_particles(const CovalentStructure &S, const typename CovalentStructure::Bond_angle_rep &angle) {
        return {S.get_particle_rep(angle, 0), S.get_particle_rep(angle, 1), S.get_particle_rep(angle, 2)};
    }

    //! The four particles of a dihedral angle, in its order.
    template <class CovalentStructure>
    std::array<typename CovalentStructure::Particle_rep, 4> get_torsion_angle_particles(const CovalentStructure &S, const typename CovalentStructure::Torsion_angle_rep &angle) {
        return {S.get_particle_rep(angle, 0), S.get_particle_rep(angle, 1), S.get_particle_rep(angle, 2), S.get_particle_rep(angle, 3)};
    }

    /**
       \brief The distance between two particles, possibly of distinct structures, and its derivatives
       with respect to the coordinates of p, then to those of q (all 0 if the particles coincide).
    */
    template <bool Derivatives = true, class ConformationType, class CovalentStructure, class ParticleHandle>
    std::pair<typename T_Conformation_traits<ConformationType>::FT, std::array<typename T_Conformation_traits<ConformationType>::FT, 6>>
    get_distance_and_gradient(const std::vector<ConformationType> &Cs, const std::vector<CovalentStructure> &Ss, const ParticleHandle &p, const ParticleHandle &q) {
        using FT = typename T_Conformation_traits<ConformationType>::FT;
        const FT d = std::sqrt(get_particles_squared_distance(Cs, Ss, p, q));
        std::array<FT, 6> derivatives{};
        if constexpr (Derivatives) {
            if (d == 0)
                return {d, derivatives};
            const auto &Sp = Ss[p.first];
            const auto &Sq = Ss[q.first];
            const auto &Cp = Cs[p.first];
            const auto &Cq = Cs[q.first];
            derivatives[0] = (Sp.get_x(Cp, p.second) - Sq.get_x(Cq, q.second)) / d;
            derivatives[1] = (Sp.get_y(Cp, p.second) - Sq.get_y(Cq, q.second)) / d;
            derivatives[2] = (Sp.get_z(Cp, p.second) - Sq.get_z(Cq, q.second)) / d;
            for (std::size_t c = 0; c < 3; ++c)
                derivatives[3 + c] = -derivatives[c];
        }
        return {d, derivatives};
    }

    /**
       \brief The bond angle, and its derivatives with respect to the coordinates of its three
       particles, in their order.

       \details With u and v the vectors of the two bonds of the angle, the angle is pi - angle(u, v),
       the convention of T_Molecular_primitive_internal_coordinates: the angle at the common particle
       when the bonds follow the angle. Computed as atan2(|u x v|, -u.v). The derivatives are 0 for a
       flat angle (0 or pi), where they are not defined.
    */
    template <bool Derivatives = true, class Conformation, class CovalentStructure>
    std::pair<typename T_Conformation_traits<Conformation>::FT, std::array<typename T_Conformation_traits<Conformation>::FT, 9>>
    get_bond_angle_and_gradient(const Conformation &C, const CovalentStructure &S, const typename CovalentStructure::Bond_angle_rep &angle) {
        namespace D = Molecular_potential_energy_detail;
        using FT = typename T_Conformation_traits<Conformation>::FT;
        const auto bond_u = S.get_bond(angle, 0), bond_v = S.get_bond(angle, 1);
        const D::Vector_3<FT> u = D::get_bond_vector(C, S, bond_u), v = D::get_bond_vector(C, S, bond_v);
        const FT sine_norms = std::sqrt(D::dot(D::cross(u, v), D::cross(u, v))); // |u||v| sin(angle(u, v))
        const FT cosine_norms = D::dot(u, v);                                    // |u||v| cos(angle(u, v))
        const FT theta = std::atan2(sine_norms, -cosine_norms);
        std::array<FT, 9> derivatives{};
        if constexpr (Derivatives) {
            if (sine_norms == 0)
                return {theta, derivatives};
            // theta = pi - alpha, alpha = angle(u, v): d theta / du = (v / |v| - cos(alpha) u / |u|) / (|u| sin(alpha))
            const FT uu = D::dot(u, u), vv = D::dot(v, v);
            const D::Vector_3<FT> du = D::combine(FT(1) / sine_norms, v, -cosine_norms / (uu * sine_norms), u);
            const D::Vector_3<FT> dv = D::combine(FT(1) / sine_norms, u, -cosine_norms / (vv * sine_norms), v);
            const auto particles = get_bond_angle_particles(S, angle);
            D::add_bond_vector_derivative(S, bond_u, particles, du, derivatives);
            D::add_bond_vector_derivative(S, bond_v, particles, dv, derivatives);
        }
        return {theta, derivatives};
    }

    /**
       \brief The torsion angle (in ]-pi, pi]), and its derivatives with respect to the coordinates of
       its four particles, in their order.

       \details With u, v and w the vectors of the three bonds of the angle, the angle is
       atan2(|v| u.(v x w), (u x v).(v x w)), the convention of T_Molecular_primitive_internal_coordinates
       (cosine from the normals u x v and v x w, sign of u.(v x w), pi when the particles are coplanar
       in trans), for dihedral and improper angles alike. Derivatives as in Blondel and Karplus (1996),
       with respect to the bond vectors; 0 when three particles are aligned, where they are not defined.
    */
    template <bool Derivatives = true, class Conformation, class CovalentStructure>
    std::pair<typename T_Conformation_traits<Conformation>::FT, std::array<typename T_Conformation_traits<Conformation>::FT, 12>>
    get_torsion_angle_and_gradient(const Conformation &C, const CovalentStructure &S, const typename CovalentStructure::Torsion_angle_rep &angle) {
        namespace D = Molecular_potential_energy_detail;
        using FT = typename T_Conformation_traits<Conformation>::FT;
        const auto bond_u = S.get_bond(angle, 0), bond_v = S.get_bond(angle, 1), bond_w = S.get_bond(angle, 2);
        const D::Vector_3<FT> u = D::get_bond_vector(C, S, bond_u), v = D::get_bond_vector(C, S, bond_v), w = D::get_bond_vector(C, S, bond_w);
        const D::Vector_3<FT> n_uv = D::cross(u, v), n_vw = D::cross(v, w);
        const FT v_norm = std::sqrt(D::dot(v, v));
        FT y = v_norm * D::dot(u, n_vw);
        if (y == 0)
            y = 0; // +0: pi, and not -pi, for coplanar particles in trans
        const FT phi = std::atan2(y, D::dot(n_uv, n_vw));
        std::array<FT, 12> derivatives{};
        if constexpr (Derivatives) {
            const FT n_uv_2 = D::dot(n_uv, n_uv), n_vw_2 = D::dot(n_vw, n_vw);
            if (n_uv_2 == 0 || n_vw_2 == 0)
                return {phi, derivatives};
            const D::Vector_3<FT> du = D::combine(v_norm / n_uv_2, n_uv, FT(0), n_uv);
            const D::Vector_3<FT> dw = D::combine(v_norm / n_vw_2, n_vw, FT(0), n_vw);
            const FT vv = v_norm * v_norm;
            const D::Vector_3<FT> dv = D::combine(-D::dot(u, v) / vv, du, -D::dot(w, v) / vv, dw);
            const auto particles = get_torsion_angle_particles(S, angle);
            D::add_bond_vector_derivative(S, bond_u, particles, du, derivatives);
            D::add_bond_vector_derivative(S, bond_v, particles, dv, derivatives);
            D::add_bond_vector_derivative(S, bond_w, particles, dw, derivatives);
        }
        return {phi, derivatives};
    }

    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Molecular_potential_energy_bond_length_term_harmonic,

       Defines the standard term associated to the bond length contribution.,

       \details Defines the standard term associated to the bond length contribution.

       \tparam ConformationType The type of the input geometric conformation\, as defined in the package \sbl_ref_package{Molecular_conformation}

       \tparam CovalentStructure The type of the input covalent structure\, as defined in the package \sbl_ref_package{Molecular_covalent_structure}

       }
    */
    template <class ConformationType, class CovalentStructure>
    class T_Molecular_potential_energy_bond_length_term_harmonic : public T_Molecular_potential_energy_term_base<ConformationType, CovalentStructure> {
        using Base = T_Molecular_potential_energy_term_base<ConformationType, CovalentStructure>;

    public:
        //! The name of the term in the decomposition of an energy (T_Molecular_potential_energy::for_each_term)
        static constexpr const char *name = "bonds";

        using typename Base::Bond_rep;
        using typename Base::Conformation;
        using typename Base::Covalent_structure;
        using typename Base::Molar_energy_quantity;

        //! Adds the energy of the bond to out, and its gradient if out has gradients.
        template <class Output>
        void operator()(const std::vector<Conformation> &Cs, const std::vector<Covalent_structure> &Ss, const std::pair<unsigned, Bond_rep> &tuple, Output &out) const {
            const CovalentStructure &S = Ss[tuple.first];
            const Bond_rep &bond = tuple.second;
            const auto p = S.get_particles(bond);
            const T_Particle_handles_pair<CovalentStructure> pair({tuple.first, p.first}, {tuple.first, p.second});
            const auto [distance, derivatives] = get_distance_and_gradient<WithGradients<Output>>(Cs, Ss, pair.first, pair.second);
            auto d = (distance * CovalentStructure::Unit_system_traits::angstroms - S.get_equilibrium_bond_length(bond));
            const auto k = S.get_bond_length_force_constant(bond);
            Molar_energy_quantity e = 0.5 * d * d * k;

            add_energy(out, e);
            if constexpr (WithGradients<Output>) {
                add_pair_gradient(out.gradients, Ss, pair, derivatives, k * d);
            }
        }

    }; // end class T_Molecular_potential_energy_bond_length_term_harmonic

    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Molecular_potential_energy_bond_angle_term_harmonic,

       Defines the standard term associated to the bond angle contribution.,

       \details Defines the standard term associated to the bond angle contribution.

       \tparam ConformationType The type of the input geometric conformation\, as defined in the package \sbl_ref_package{Molecular_conformation}

       \tparam CovalentStructure The type of the input covalent structure\, as defined in the package \sbl_ref_package{Molecular_covalent_structure}

       }
    */
    template <class ConformationType, class CovalentStructure>
    class T_Molecular_potential_energy_bond_angle_term_harmonic : public T_Molecular_potential_energy_term_base<ConformationType, CovalentStructure> {
        using Base = T_Molecular_potential_energy_term_base<ConformationType, CovalentStructure>;

    public:
        //! The name of the term in the decomposition of an energy (T_Molecular_potential_energy::for_each_term)
        static constexpr const char *name = "angles";

        using typename Base::Bond_angle_rep;
        using typename Base::Conformation;
        using typename Base::Covalent_structure;
        using typename Base::Molar_energy_quantity;
        using typename Base::Unit_system_traits;

        //! Adds the energy of the bond angle to out, and its gradient if out has gradients.
        template <class Output>
        void operator()(const std::vector<Conformation> &Cs, const std::vector<Covalent_structure> &Ss, const std::pair<unsigned, Bond_angle_rep> &tuple, Output &out) const {
            const ConformationType &C = Cs[tuple.first];
            const CovalentStructure &S = Ss[tuple.first];
            const Bond_angle_rep &angle = tuple.second;
            const auto [theta, derivatives] = get_bond_angle_and_gradient<WithGradients<Output>>(C, S, angle);
            auto d = theta * Unit_system_traits::radians - S.get_equilibrium_bond_angle(angle);
            const auto k = S.get_bond_angle_force_constant(angle);
            Molar_energy_quantity e = 0.5 * d * d * k;

            add_energy(out, e);
            if constexpr (WithGradients<Output>) {
                add_particles_gradient(out.gradients[tuple.first], S, get_bond_angle_particles(S, angle), derivatives,
                                       k * d * Unit_system_traits::radians / Unit_system_traits::angstroms);
            }
        }

    }; // end class T_Molecular_potential_energy_bond_angle_term_harmonic

    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Molecular_potential_energy_bond_angle_term_Urey_Bradley,

       Defines the Urey-Bradley term associated to a bond angle.,

       \details For some angles\, in addition to the standard bond
       stretching and angle bending\, this harmonic term account for
       the distance between the first and last particles of an angle.

       \tparam ConformationType The type of the input geometric conformation\, as defined in the package \sbl_ref_package{Molecular_conformation}

       \tparam CovalentStructure The type of the input covalent structure\, as defined in the package \sbl_ref_package{Molecular_covalent_structure}

       }
    */
    template <class ConformationType, class CovalentStructure>
    class T_Molecular_potential_energy_bond_angle_term_Urey_Bradley : public T_Molecular_potential_energy_term_base<ConformationType, CovalentStructure> {
        using Base = T_Molecular_potential_energy_term_base<ConformationType, CovalentStructure>;

    public:
        //! The name of the term in the decomposition of an energy (T_Molecular_potential_energy::for_each_term)
        static constexpr const char *name = "urey_bradley";

        using typename Base::Bond_angle_rep;
        using typename Base::Conformation;
        using typename Base::Covalent_structure;
        using typename Base::Molar_energy_quantity;

        //! Adds the Urey-Bradley energy of the bond angle to out, and its gradient if out has gradients.
        template <class Output>
        void operator()(const std::vector<Conformation> &Cs, const std::vector<Covalent_structure> &Ss, const std::pair<unsigned, Bond_angle_rep> &tuple, Output &out) const {
            const CovalentStructure &S = Ss[tuple.first];
            const Bond_angle_rep &angle = tuple.second;
            const T_Particle_handles_pair<CovalentStructure> pair({tuple.first, S.get_particle_rep(angle, 0)}, {tuple.first, S.get_particle_rep(angle, 2)});
            const auto [distance, derivatives] = get_distance_and_gradient<WithGradients<Output>>(Cs, Ss, pair.first, pair.second);
            auto d = (distance * CovalentStructure::Unit_system_traits::angstroms - S.get_equilibrium_Urey_Bradley(angle));
            const auto k = S.get_Urey_Bradley_force_constant(angle);
            Molar_energy_quantity e = d * d * k;

            add_energy(out, e);
            if constexpr (WithGradients<Output>) {
                add_pair_gradient(out.gradients, Ss, pair, derivatives, 2. * k * d);
            }
        }

    }; // end class T_Molecular_potential_energy_bond_angle_term_Urey_Bradley

    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Molecular_potential_energy_torsion_angle_term_harmonic,

       Harmonic term of a dihedral angle: the improper angles of CHARMM.,

       \details The energy k/2 (phi - phi0)^2\, the difference of angles phi - phi0 being taken in
       [-pi\, pi]\, so that the energy is continuous when phi goes through +-pi. The parameters (k\, phi0)
       are those of get_improper_angle_parameters.

       \tparam ConformationType The type of the input geometric conformation\, as defined in the package \sbl_ref_package{Molecular_conformation}

       \tparam CovalentStructure The type of the input covalent structure\, as defined in the package \sbl_ref_package{Molecular_covalent_structure}

       }
    */
    template <class ConformationType, class CovalentStructure>
    class T_Molecular_potential_energy_torsion_angle_term_harmonic : public T_Molecular_potential_energy_term_base<ConformationType, CovalentStructure> {
        using Base = T_Molecular_potential_energy_term_base<ConformationType, CovalentStructure>;

    public:
        //! The name of the term in the decomposition of an energy (T_Molecular_potential_energy::for_each_term)
        static constexpr const char *name = "propers";

        using typename Base::Conformation;
        using typename Base::Covalent_structure;
        using typename Base::Molar_energy_quantity;
        using typename Base::Torsion_angle_rep;
        using typename Base::Unit_system_traits;

        //! Adds the energy of the dihedral angle to out, and its gradient if out has gradients.
        template <class Output>
        void operator()(const std::vector<Conformation> &Cs, const std::vector<Covalent_structure> &Ss, const std::pair<unsigned, Torsion_angle_rep> &tuple, Output &out) const {
            const ConformationType &C = Cs[tuple.first];
            const CovalentStructure &S = Ss[tuple.first];
            const Torsion_angle_rep &angle = tuple.second;
            const auto [torsion_angle, derivatives] = get_torsion_angle_and_gradient<WithGradients<Output>>(C, S, angle);
            const auto [periodicity, phi0, k] = S.get_improper_angle_parameters(angle);

            // phi - phi0 in [-pi, pi] (B33): its derivative with respect to phi is 1
            auto diff = std::remainder(torsion_angle - Unit_system_traits::value(phi0), 2 * std::numbers::pi) * Unit_system_traits::radians;
            Molar_energy_quantity e = 0.5 * k * diff * diff;

            add_energy(out, e);
            if constexpr (WithGradients<Output>) {
                add_particles_gradient(out.gradients[tuple.first], S, get_torsion_angle_particles(S, angle), derivatives,
                                       k * diff * Unit_system_traits::radians / Unit_system_traits::angstroms);
            }
        }

    }; // end class T_Molecular_potential_energy_torsion_angle_term_harmonic

    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Molecular_potential_energy_torsion_angle_term_periodic,

       Defines the periodic term associated to the proper dihedral angle contribution.,

       \details Note that if this term is used\, 1-4 LJ special interactions have to be included (i.e interactions between first and fourth particles of a proper dihedral angle).

       \tparam ConformationType The type of the input geometric conformation\, as defined in the package \sbl_ref_package{Molecular_conformation}

       \tparam CovalentStructure The type of the input covalent structure\, as defined in the package \sbl_ref_package{Molecular_covalent_structure}

       }
    */
    template <class ConformationType, class CovalentStructure>
    class T_Molecular_potential_energy_torsion_angle_term_periodic : public T_Molecular_potential_energy_term_base<ConformationType, CovalentStructure> {
        using Base = T_Molecular_potential_energy_term_base<ConformationType, CovalentStructure>;

    public:
        //! The name of the term in the decomposition of an energy (T_Molecular_potential_energy::for_each_term)
        static constexpr const char *name = "propers";

        using typename Base::Conformation;
        using typename Base::Covalent_structure;
        using typename Base::FT;
        using typename Base::Molar_energy_quantity;
        using typename Base::Torsion_angle_rep;
        using typename Base::Unit_system_traits;

        //! Adds the energy of the dihedral angle to out, and its gradient if out has gradients.
        template <class Output>
        void operator()(const std::vector<Conformation> &Cs, const std::vector<Covalent_structure> &Ss, const std::pair<unsigned, Torsion_angle_rep> &tuple, Output &out) const {
            const ConformationType &C = Cs[tuple.first];
            const CovalentStructure &S = Ss[tuple.first];
            const Torsion_angle_rep &angle = tuple.second;
            const auto [phi, derivatives] = get_torsion_angle_and_gradient<WithGradients<Output>>(C, S, angle);

            Molar_energy_quantity e = 0. * Unit_system_traits::kilojoules / Unit_system_traits::moles;
            // Derivative of the energy with respect to phi
            Molar_energy_quantity de = 0. * Unit_system_traits::kilojoules / Unit_system_traits::moles;

            for (unsigned i = 0; i < S.get_torsion_angle_number_of_periods(angle); i++) {

                auto params = S.get_torsion_angle_parameters(angle, i);
                FT pn = std::get<0>(params);
                auto phi0 = std::get<1>(params);
                auto k = std::get<2>(params);
                const FT x = pn * phi - Unit_system_traits::value(phi0);
                e += (1 + std::cos(x)) * k;
                if constexpr (WithGradients<Output>)
                    de -= pn * std::sin(x) * k;
            }

            add_energy(out, e);
            if constexpr (WithGradients<Output>) {
                add_particles_gradient(out.gradients[tuple.first], S, get_torsion_angle_particles(S, angle), derivatives,
                                       de / Unit_system_traits::angstroms);
            }
        }

    }; // end class T_Molecular_potential_energy_torsion_angle_term_periodic

    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Molecular_potential_energy_improper_angle_term,

       Term of an improper dihedral angle\, periodic (Amber) or harmonic (CHARMM).,

       \details An improper with periodic terms (get_improper_angle_number_of_periods > 0) has the energy
       sum_n k_n (1 + cos(n phi - phase_n))\, as a proper dihedral (get_improper_angle_periodic_parameters);
       an improper without has the harmonic energy k/2 (phi - phi0)^2\, the difference of angles phi - phi0
       being taken in [-pi\, pi] (get_improper_angle_parameters).

       \tparam ConformationType The type of the input geometric conformation\, as defined in the package \sbl_ref_package{Molecular_conformation}

       \tparam CovalentStructure The type of the input covalent structure\, as defined in the package \sbl_ref_package{Molecular_covalent_structure}
       }
    */
    template <class ConformationType, class CovalentStructure>
    class T_Molecular_potential_energy_improper_angle_term : public T_Molecular_potential_energy_term_base<ConformationType, CovalentStructure> {
        using Base = T_Molecular_potential_energy_term_base<ConformationType, CovalentStructure>;

    public:
        //! The name of the term in the decomposition of an energy (T_Molecular_potential_energy::for_each_term)
        static constexpr const char *name = "impropers";

        using typename Base::Conformation;
        using typename Base::Covalent_structure;
        using typename Base::FT;
        using typename Base::Molar_energy_quantity;
        using typename Base::Torsion_angle_rep;
        using typename Base::Unit_system_traits;

        //! Adds the energy of the improper angle to out, and its gradient if out has gradients.
        template <class Output>
        void operator()(const std::vector<Conformation> &Cs, const std::vector<Covalent_structure> &Ss, const std::pair<unsigned, Torsion_angle_rep> &tuple, Output &out) const {
            const ConformationType &C = Cs[tuple.first];
            const CovalentStructure &S = Ss[tuple.first];
            const Torsion_angle_rep &angle = tuple.second;
            const auto [phi, derivatives] = get_torsion_angle_and_gradient<WithGradients<Output>>(C, S, angle);

            Molar_energy_quantity e = 0. * Unit_system_traits::kilojoules / Unit_system_traits::moles;
            // Derivative of the energy with respect to phi
            Molar_energy_quantity de = 0. * Unit_system_traits::kilojoules / Unit_system_traits::moles;

            const unsigned number_of_periods = S.get_improper_angle_number_of_periods(angle);
            if (number_of_periods == 0) {
                const auto [periodicity, phi0, k] = S.get_improper_angle_parameters(angle);
                // phi - phi0 in [-pi, pi]: its derivative with respect to phi is 1
                const auto diff = std::remainder(phi - Unit_system_traits::value(phi0), 2 * std::numbers::pi) * Unit_system_traits::radians;
                e = 0.5 * k * diff * diff;
                de = k * diff * Unit_system_traits::radians;
            } else
                for (unsigned i = 0; i < number_of_periods; i++) {
                    const auto [periodicity, phase, k] = S.get_improper_angle_periodic_parameters(angle, i);
                    const FT x = FT(periodicity) * phi - Unit_system_traits::value(phase);
                    e += (1 + std::cos(x)) * k;
                    if constexpr (WithGradients<Output>)
                        de -= FT(periodicity) * std::sin(x) * k;
                }

            add_energy(out, e);
            if constexpr (WithGradients<Output>) {
                add_particles_gradient(out.gradients[tuple.first], S, get_torsion_angle_particles(S, angle), derivatives,
                                       de / Unit_system_traits::angstroms);
            }
        }

    }; // end class T_Molecular_potential_energy_improper_angle_term

    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Molecular_potential_energy_cmap_pair_term,

       CMAP term of a pair of dihedral angles (CHARMM\, ff19SB)\, as in OpenMM.,

       \details The pair (visited by T_Cmap_pairs_visitor) has five particles: phi = 0-1-2-3\, psi = 1-2-3-4.
       With phi and psi in [0\, 2 pi)\, delta = 2 pi / n (n: the size of the grid)\, phi = (i + t) delta and
       psi = (j + u) delta\, the energy is the sum over a and b of c[4 a + b] t^a u^b\, c being the bicubic coefficients of
       the cell (i\, j) of the grid of the pair (get_cmap_cell_coefficients); its derivatives with respect to
       phi and psi are those with respect to t and u divided by delta (OpenMM\, ReferenceCMAPTorsionIxn).

       \tparam ConformationType The type of the input geometric conformation\, as defined in the package \sbl_ref_package{Molecular_conformation}

       \tparam CovalentStructure The type of the input covalent structure: a T_Molecular_covalent_structure_FF_parameterized
       }
    */
    template <class ConformationType, class CovalentStructure>
    class T_Molecular_potential_energy_cmap_pair_term : public T_Molecular_potential_energy_term_base<ConformationType, CovalentStructure> {
        using Base = T_Molecular_potential_energy_term_base<ConformationType, CovalentStructure>;

    public:
        //! The name of the term in the decomposition of an energy (T_Molecular_potential_energy::for_each_term)
        static constexpr const char *name = "cmap";

        using typename Base::Conformation;
        using typename Base::Covalent_structure;
        using typename Base::FT;
        using typename Base::Molar_energy_quantity;
        using typename Base::Torsion_angle_rep;
        using typename Base::Unit_system_traits;

        //! Adds the energy of the CMAP pair to out, and its gradient if out has gradients.
        template <class Output, class CmapPair>
        void operator()(const std::vector<Conformation> &Cs, const std::vector<Covalent_structure> &Ss, const std::pair<unsigned, CmapPair> &tuple, Output &out) const {
            const ConformationType &C = Cs[tuple.first];
            const CovalentStructure &S = Ss[tuple.first];
            const CmapPair &pair = tuple.second;

            // phi and psi, in [0, 2 pi), and their derivatives
            std::array<Torsion_angle_rep, 2> angles;
            std::array<FT, 2> values;
            std::array<std::array<FT, 12>, 2> derivatives;
            for (unsigned k = 0; k < 2; k++) {
                angles[k].atom_1 = pair.atoms[k];
                angles[k].atom_2 = pair.atoms[k + 1];
                angles[k].atom_3 = pair.atoms[k + 2];
                angles[k].atom_4 = pair.atoms[k + 3];
                const auto [angle, angle_derivatives] = get_torsion_angle_and_gradient<WithGradients<Output>>(C, S, angles[k]);
                values[k] = std::fmod(angle, 2 * std::numbers::pi);
                if (values[k] < 0)
                    values[k] += 2 * std::numbers::pi;
                derivatives[k] = angle_derivatives;
            }

            // the cell of (phi, psi), and the positions t, u in the cell
            const unsigned n = S.get_cmap_grid_size(pair.grid);
            const FT delta = 2 * std::numbers::pi / n;
            const unsigned i = std::min(unsigned(values[0] / delta), n - 1), j = std::min(unsigned(values[1] / delta), n - 1);
            const FT t = values[0] / delta - i, u = values[1] / delta - j;
            const auto &c = S.get_cmap_cell_coefficients(pair.grid, i + n * j);
            auto v = [&](unsigned k) { return Unit_system_traits::value(c[k]); };

            // the energy and its derivatives with respect to t and u (Horner)
            FT e = 0, de_dt = 0, de_du = 0;
            for (int a = 3; a >= 0; a--) {
                e = t * e + ((v(4 * a + 3) * u + v(4 * a + 2)) * u + v(4 * a + 1)) * u + v(4 * a);
                de_dt = u * de_dt + (3 * v(12 + a) * t + 2 * v(8 + a)) * t + v(4 + a);
                de_du = t * de_du + (3 * v(4 * a + 3) * u + 2 * v(4 * a + 2)) * u + v(4 * a + 1);
            }

            add_energy(out, e * Unit_system_traits::energy_unit / Unit_system_traits::amount_unit);
            if constexpr (WithGradients<Output>) {
                const std::array<FT, 2> de = {de_dt / delta, de_du / delta};
                for (unsigned k = 0; k < 2; k++)
                    add_particles_gradient(out.gradients[tuple.first], S, get_torsion_angle_particles(S, angles[k]), derivatives[k],
                                           de[k] * Unit_system_traits::energy_unit / Unit_system_traits::amount_unit / Unit_system_traits::angstroms);
            }
        }

    }; // end class T_Molecular_potential_energy_cmap_pair_term

    //! The relations (1-2, 1-3, 1-4) of a pair of particles of a same structure, looked up once for all
    //! the constants of the pair; 0 for distinct structures.
    template <class CovalentStructure, class ParticleHandlesPair>
    unsigned char get_pair_relations(const std::vector<CovalentStructure> &Ss, const ParticleHandlesPair &p) {
        if (p.first.first != p.second.first)
            return 0;
        return Ss[p.first.first].get_relations(p.first.second, p.second.second);
    }

    /**
       \brief The Lennard-Jones constants (epsilon, repulsive, attractive) of a pair of particles,
       possibly of distinct structures.

       \details For a pair of a same structure, those of the structure, with its exclusions and 1-4
       scales; for distinct structures (never 1-2, 1-3 or 1-4), those of the accessors with two structures.
    */
    template <class CovalentStructure, class ParticleHandlesPair>
    auto get_Lennard_Jones_parameters(const std::vector<CovalentStructure> &Ss, const ParticleHandlesPair &p, unsigned char relations = 0) {
        const CovalentStructure &Si = Ss[p.first.first];
        const CovalentStructure &Sj = Ss[p.second.first];
        const auto i = p.first.second, j = p.second.second;
        if (p.first.first != p.second.first)
            return std::make_tuple(Si.get_Lennard_Jones_epsilon_constant(i, Sj, j), Si.get_Lennard_Jones_repulsive_constant(i, Sj, j),
                                   Si.get_Lennard_Jones_attractive_constant(i, Sj, j));
        return Si.get_Lennard_Jones_parameters(i, j, relations);
    }

    //! The Coulomb constants (dielectric constant, charges of the two particles) of a pair of particles: as get_Lennard_Jones_parameters.
    template <class CovalentStructure, class ParticleHandlesPair>
    auto get_Coulomb_parameters(const std::vector<CovalentStructure> &Ss, const ParticleHandlesPair &p, unsigned char relations = 0) {
        const CovalentStructure &Si = Ss[p.first.first];
        const CovalentStructure &Sj = Ss[p.second.first];
        const auto i = p.first.second, j = p.second.second;
        if (p.first.first != p.second.first)
            return std::make_tuple(Si.get_dielectric_constant(i, Sj, j), Si.get_electrostatic_charge(i), Sj.get_electrostatic_charge(j));
        return Si.get_Coulomb_parameters(i, j, relations);
    }

    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Molecular_potential_energy_pair_term,

       Lennard-Jones and/or Coulomb energy of a pair of particles.,

       \details The Lennard-Jones energy epsilon (A / d^12 + B / d^6) and the Coulomb energy
       qi qj / (eps0 d) (none if eps0 = 0) of a pair of particles\, possibly of distinct structures\, at
       the distance d. The terms T_Molecular_potential_energy_Lennard_Jones_term\,
       T_Molecular_potential_energy_electrostatic_term and T_Molecular_potential_energy_LJ_and_Coulomb_term
       are this term with one or both energies; with both\, the distance and the pair are read once\,
       and a contribution visits the pairs once instead of once per energy.

       \tparam ConformationType The type of the input geometric conformation\, as defined in the package \sbl_ref_package{Molecular_conformation}

       \tparam CovalentStructure The type of the input covalent structure\, as defined in the package \sbl_ref_package{Molecular_covalent_structure}

       \tparam WithLennardJones Whether the term has the Lennard-Jones energy.

       \tparam WithCoulomb Whether the term has the Coulomb energy.

       }
    */
    template <class ConformationType, class CovalentStructure, bool WithLennardJones, bool WithCoulomb>
    class T_Molecular_potential_energy_pair_term : public T_Molecular_potential_energy_term_base<ConformationType, CovalentStructure> {
        using Base = T_Molecular_potential_energy_term_base<ConformationType, CovalentStructure>;
        static_assert(WithLennardJones || WithCoulomb, "T_Molecular_potential_energy_pair_term: no energy");

    public:
        //! The name of the term in the decomposition of an energy (T_Molecular_potential_energy::for_each_term)
        static constexpr const char *name = WithLennardJones ? (WithCoulomb ? "lennard_jones_and_coulomb" : "lennard_jones") : "coulomb";

        using typename Base::Conformation;
        using typename Base::Covalent_structure;
        using typename Base::FT;
        using typename Base::Molar_energy_quantity;
        using typename Base::Particle_handles_pair;
        using typename Base::Unit_system_traits;

        //! Adds the energy of the pair p to out, and its gradient if out has gradients.
        template <class Output>
        void operator()(const std::vector<Conformation> &Cs, const std::vector<Covalent_structure> &Ss, const Particle_handles_pair &p, Output &out) const {
            using Molar_energy_gradient_quantity = typename Unit_system_traits::Molar_energy_gradient_quantity;
            const FT d2 = get_particles_squared_distance(Cs, Ss, p.first, p.second);
            Molar_energy_quantity e = 0. * Molar_energy_quantity();
            Molar_energy_gradient_quantity de = 0. * Molar_energy_gradient_quantity(); // derivative of the energy with respect to the distance
            const unsigned char relations = get_pair_relations(Ss, p);
            if constexpr (WithLennardJones) {
                const auto [eps, rep, att] = get_Lennard_Jones_parameters(Ss, p, relations);
                const auto distance2 = d2 * Unit_system_traits::angstroms * Unit_system_traits::angstroms;
                const auto distance6 = distance2 * distance2 * distance2;
                e += eps * (rep / distance6 + att) / distance6;
                if constexpr (WithGradients<Output>)
                    de += -6. * eps * (att + 2. * rep / distance6) / (distance6 * (std::sqrt(d2) * Unit_system_traits::angstroms));
            }
            if constexpr (WithCoulomb) {
                const auto [eps0, qi, qj] = get_Coulomb_parameters(Ss, p, relations);
                if (Unit_system_traits::value(eps0) != 0) {
                    const auto d = std::sqrt(d2) * Unit_system_traits::angstroms;
                    e += qi * qj / (eps0 * d);
                    if constexpr (WithGradients<Output>)
                        de += -qi * qj / (eps0 * d * d);
                } else if constexpr (!WithLennardJones)
                    return; // no energy
            }
            add_energy(out, e);
            if constexpr (WithGradients<Output>)
                add_pair_gradient(out.gradients, Ss, p, get_distance_and_gradient(Cs, Ss, p.first, p.second).second, de);
        }

    }; // end class T_Molecular_potential_energy_pair_term

    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Molecular_potential_energy_Lennard_Jones_term,

       Defines the standard term associated to the Lennard Jones contribution.,

       \details T_Molecular_potential_energy_pair_term with the Lennard-Jones energy only.

       }
    */
    template <class ConformationType, class CovalentStructure>
    class T_Molecular_potential_energy_Lennard_Jones_term
        : public T_Molecular_potential_energy_pair_term<ConformationType, CovalentStructure, true, false> {};

    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Molecular_potential_energy_electrostatic_term,

       Defines a standard term associated to the electrostatic contribution.,

       \details T_Molecular_potential_energy_pair_term with the Coulomb energy only.

       }
    */
    template <class ConformationType, class CovalentStructure>
    class T_Molecular_potential_energy_electrostatic_term
        : public T_Molecular_potential_energy_pair_term<ConformationType, CovalentStructure, false, true> {};

    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Molecular_potential_energy_LJ_and_Coulomb_term,

       Lennard-Jones and electrostatic energies of a pair of particles in one term.,

       \details T_Molecular_potential_energy_pair_term with both energies: the sum of
       T_Molecular_potential_energy_Lennard_Jones_term and T_Molecular_potential_energy_electrostatic_term\,
       computed in one pass.

       }
    */
    template <class ConformationType, class CovalentStructure>
    class T_Molecular_potential_energy_LJ_and_Coulomb_term
        : public T_Molecular_potential_energy_pair_term<ConformationType, CovalentStructure, true, true> {};

} // namespace SBL::CSB

#endif // _SBL_CSB_MOLECULAR_POTENTIAL_ENERGY_TERMS_HPP_
