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

#ifndef _SBL_IO_POTENTIAL_ENERGY_PARAMETERS_LOADER_HPP_
#define _SBL_IO_POTENTIAL_ENERGY_PARAMETERS_LOADER_HPP_

/**
   \file Potential_energy_parameters_loader.hpp
   \brief Representation of force field parameters for potential energy calculations.
   \author Frederic Cazals and Tom Dreyfus and Nelson Feyeux
   \details
   <b>Namespace</b>: SBL::IO\n
*/

#include <SBL/IO/Loader_base.hpp>
#include <SBL/CSB/Particle_info_traits.hpp>

#include <boost/regex.hpp>
#include <boost/filesystem.hpp>

#if __has_include(<rapidxml.hpp>)
#include <rapidxml.hpp>
#include <rapidxml_utils.hpp>
#elif __has_include(<rapidxml.h>)
#include <rapidxml.h>
#include <rapidxml_utils.h>
#else
#error "Cannot find RapidXML header"
#endif

// Used for reading rational numbers from file
#include <CGAL/Gmpq.h>

#include <algorithm>
#include <array>
#include <cassert>
#include <fstream>
#include <iostream>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <type_traits>
#include <vector>

namespace SBL::IO {

    /**
       \sbl_add_package_main_class{Molecular_potential_energy, T_Potential_energy_parameters_loader,

       Loader of the force field parameters from an OpenMM XML file.,

       \details The parameters of a tuple of particles are looked up from the classes of the particles\, "*" being a
       wildcard. The look-ups go through strings: T_Molecular_covalent_structure_FF_parameterized_builder makes them once per
       structure.

       \tparam CovalentStructure The covalent structure\, as defined in the package \sbl_ref_package{Molecular_covalent_structure}

       \tparam UnitSystemTraits The unit system of the parameters (e.g. SBL::Models::T_Unit_system_traits_AKMA)

       \tparam FT Floating-point number type (default: double)
       }
    */
    template <class CovalentStructure, class UnitSystemTraits, class FT = double>
    class T_Potential_energy_parameters_loader : public SBL::IO::Loader_base {

    public:
        typedef T_Potential_energy_parameters_loader<CovalentStructure, UnitSystemTraits, FT> Self;
        typedef SBL::IO::Loader_base Base;

        typedef CovalentStructure Covalent_structure;
        typedef UnitSystemTraits Unit_system_traits;
        typedef typename CovalentStructure::Particle_rep Particle_rep;

        typedef typename UnitSystemTraits::Length_quantity Length_quantity;
        typedef typename UnitSystemTraits::Angle_quantity Angle_quantity;
        typedef typename UnitSystemTraits::Molar_energy_quantity Molar_energy_quantity;
        typedef typename UnitSystemTraits::Bond_force_constant_quantity Bond_force_constant_quantity;
        typedef typename UnitSystemTraits::Angle_force_constant_quantity Angle_force_constant_quantity;
        typedef typename UnitSystemTraits::Charge_quantity Charge_quantity;
        typedef typename UnitSystemTraits::LJ_6_quantity LJ_6_quantity;
        typedef typename UnitSystemTraits::LJ_12_quantity LJ_12_quantity;
        typedef typename UnitSystemTraits::Dielectric_constant_quantity Dielectric_constant_quantity;

        typedef std::map<unsigned, std::string> Index_to_type_map;
        typedef std::map<std::string, unsigned> Name_to_index_map;

        //! Parameters of the tuples of N particles, by the classes of the particles ("*" for a wildcard)
        template <std::size_t N, class Value>
        using Tuple_map = std::map<std::array<std::string, N>, Value>;

        //! The parameters of a harmonic term: equilibrium value and force constant
        template <class Value, class Constant>
        struct Harmonic_parameters {
            Value value = Value();
            Constant k = Constant();
        };

        //! A term of a periodic dihedral: phase and force constant
        template <class Constant>
        struct Periodic_term {
            Angle_quantity phase = Angle_quantity();
            Constant k = Constant();
        };

        //! The terms of a periodic dihedral, by periodicity
        template <class Constant>
        using Periodic_terms = std::map<unsigned, Periodic_term<Constant>>;

        typedef std::map<unsigned, Length_quantity> Unary_length_nonbonded_map;
        typedef std::map<unsigned, Molar_energy_quantity> Unary_energy_nonbonded_map;
        typedef std::map<unsigned, Charge_quantity> Unary_charge_map;
        typedef std::vector<std::vector<Molar_energy_quantity>> Binary_coefficients_parameters_map;

        //! \name Attributes
        //! @{

        //! Input file name for this force field
        inline static std::string s_file_name = "";

        //! The file read by load(), empty before, and the units it was read with
        inline static std::string s_loaded_file_name = "";
        inline static std::array<bool, 4> s_loaded_units = {};

        //! Multiplicative factor for distance terms
        inline static bool s_is_nanometer = false;

        inline static bool s_is_kilojoule = false;

        //! Tag for the unit for angles. If degree, convert them in radian
        inline static bool s_is_degree = false;

        //! Tag for the unit for electric charge. If coulomb, convert them in q electron
        inline static bool s_is_coulomb = false;

        inline static bool s_ignore_1_3_interactions = false;

        //! Molecule types : mapping between their name and their
        //! representation here for accessing the parameters.
        inline static Index_to_type_map s_index_to_type;

        inline static Name_to_index_map s_name_to_index;

        //! Force fields whose atom types are named (recent OpenMM layout, e.g. protein-CX): the class of
        //! each named type, and the integer types created for it from the residues, which receive its
        //! Lennard-Jones parameters.
        inline static std::map<std::string, std::string> s_named_type_to_class;

        inline static std::map<std::string, std::vector<unsigned>> s_named_type_to_indices;

        //! The element of each type (named, or integer in the SBL layout)
        inline static std::map<std::string, std::string> s_named_type_to_element;

        //! CHARMM: the residue templates name the atoms as CHARMM does (HN, HB1/HB2...), the covalent
        //! structures as the PDB does (H, HB2/HB3...): the atoms of the amino acids are registered under
        //! their PDB names (get_pdb_atom_names). Set by set_parameters_charmm.
        inline static bool s_charmm_atom_names = false;

        //! Secondary structure associated to the input molecule, if any
        //! : the integer corresponds to the secondary structure type
        //! index in corresponding arrays
        inline static std::vector<unsigned> s_secondary_structure;

        //! Bonds: equilibrium length and force constant (rk_r/2 in Wales code), by the classes of the two particles
        inline static Tuple_map<2, Harmonic_parameters<Length_quantity, Bond_force_constant_quantity>> s_bond_parameters;

        //! Bond angles: equilibrium angle and force constant (rk_theta/2 in Wales code)
        inline static Tuple_map<3, Harmonic_parameters<Angle_quantity, Angle_force_constant_quantity>> s_bond_angle_parameters;

        //! Urey-Bradley: equilibrium 1-3 distance and force constant
        inline static Tuple_map<3, Harmonic_parameters<Length_quantity, Bond_force_constant_quantity>> s_Urey_Bradley_parameters;

        //! Proper dihedrals: phase and force constant of each periodicity
        inline static Tuple_map<4, Periodic_terms<Molar_energy_quantity>> s_torsion_angle_terms;

        //! An improper dihedral of the file: the classes of its particles, the central one first ("*" for
        //! a wildcard), the rule of OpenMM ordering its particles ("amber", "charmm" or "default"), and its
        //! parameters: the periodic terms (PeriodicTorsionForce), or a harmonic term (CustomTorsionForce of
        //! CHARMM: equilibrium angle and force constant k of k/2 (phi - phi0)^2)
        struct Improper_definition {
            std::array<std::string, 4> classes;
            bool has_wildcard = false;
            std::string ordering;
            Periodic_terms<Molar_energy_quantity> periodic_terms;
            Harmonic_parameters<Angle_quantity, Angle_force_constant_quantity> harmonic;
        };

        //! The improper dihedrals of the PeriodicTorsionForce and of the CustomTorsionForce, in the order of
        //! the file: as in OpenMM, each list gives its own impropers (for_each_improper)
        inline static std::vector<Improper_definition> s_periodic_improper_definitions;
        inline static std::vector<Improper_definition> s_harmonic_improper_definitions;

        //! The type of each integer type (its name in the file: integer for the SBL layout), and the element
        //! and mass of each type (AtomTypes), for ordering the particles of the impropers as OpenMM does
        inline static std::map<unsigned, std::string> s_index_to_type_name;
        inline static std::map<std::string, FT> s_type_to_mass;

        //! The index of each atom in its residue template ("RESIDUE-ATOM"), for ordering the particles of
        //! the impropers as OpenMM does (Amber)
        inline static std::map<std::string, unsigned> s_name_to_template_index;

        //! A CMAP grid of the files of OpenMM (CMAPTorsionForce): size x size energies, energies[i + size j]
        //! being the energy at the dihedral angles phi = 2 pi i / size and psi = 2 pi j / size; and the 16
        //! coefficients of the bicubic interpolation in each cell (i, j), at coefficients[i + size j]: the
        //! energy at phi = (i + t) delta, psi = (j + u) delta (delta = 2 pi / size, t and u in [0, 1]) is
        //! sum_{a, b} coefficients[4 a + b] t^a u^b (compute_cmap_coefficients)
        struct Cmap_grid {
            unsigned size = 0;
            std::vector<Molar_energy_quantity> energies;
            std::vector<std::array<Molar_energy_quantity, 16>> coefficients;
        };

        //! A particle of a CMAP definition: a class (is_class) or a type of the file, "*" for any
        struct Cmap_particle {
            bool is_class = true;
            std::string name = "*";
        };

        //! A CMAP definition of the files of OpenMM: the five particles of the two dihedrals (phi = 1-2-3-4,
        //! psi = 2-3-4-5), and the index of their grid in s_cmap_grids
        struct Cmap_definition {
            std::array<Cmap_particle, 5> particles;
            bool has_wildcard = false;
            unsigned grid = 0;
        };

        //! The CMAP grids and definitions of the CMAPTorsionForce, in the order of the file
        inline static std::vector<Cmap_grid> s_cmap_grids;
        inline static std::vector<Cmap_definition> s_cmap_definitions;

        //! Defines the four coefficients for each secondary structure element.
        inline static Binary_coefficients_parameters_map s_dihedral_coefficients;

        //! For attractive vdW potential energy calculations
        inline static Tuple_map<2, LJ_6_quantity> s_Lennard_Jones_attractive_constants;

        //! For repulsive vdW potential energy calculations
        inline static Tuple_map<2, LJ_12_quantity> s_Lennard_Jones_repulsive_constants;

        //! For epsilon vdW potential energy calculations
        inline static Unary_energy_nonbonded_map s_Lennard_Jones_epsilon_constants;

        //! For sigma vdW potential energy calculations
        inline static Unary_length_nonbonded_map s_Lennard_Jones_sigma_constants;

        //! Sigma and epsilon of the 1-4 pairs, if the force field gives them (CHARMM, LennardJonesForce)
        inline static Unary_length_nonbonded_map s_Lennard_Jones_sigma14_constants;
        inline static Unary_energy_nonbonded_map s_Lennard_Jones_epsilon14_constants;

        //! Sigma and epsilon of the pairs of classes that do not follow the mixing rules (NBFIX of CHARMM,
        //! classes in increasing order), for all their pairs, 1-4 pairs included, as in OpenMM
        inline static Tuple_map<2, std::pair<Length_quantity, Molar_energy_quantity>> s_Lennard_Jones_pair_fixes;

        //! fudge Lennard Jones constant
        inline static FT s_fudge_LJ_constant = 1;
        inline static FT s_fudge_LJ14_constant = 1;

        //! electrostatic charges (default is 0 for all)
        inline static Unary_charge_map s_electrostatic_charges;

        //! fudge screening factor constant
        inline static FT s_fudge_QQ_constant = 1;
        inline static FT s_fudge_QQ14_constant = 1;

        //! @}
        //! \name Units of the input file
        //! @{

        static Length_quantity get_input_length_unit(void) {
            return s_is_nanometer ? 1. * UnitSystemTraits::nanometers : 1. * UnitSystemTraits::angstroms;
        }

        static Molar_energy_quantity get_input_molar_energy_unit(void) {
            return s_is_kilojoule ? 1. * UnitSystemTraits::kilojoules / UnitSystemTraits::moles : 1. * UnitSystemTraits::kilocalories / UnitSystemTraits::moles;
        }

        static Angle_quantity get_input_angle_unit(void) {
            return s_is_degree ? 1. * UnitSystemTraits::degrees : 1. * UnitSystemTraits::radians;
        }

        static Charge_quantity get_input_charge_unit(void) {
            return s_is_coulomb ? 1. * UnitSystemTraits::coulombs : 1. * UnitSystemTraits::q_electron;
        }

        //! @}
        //! \name Setters, from values in the units of the input file
        //! @{

        static void set_equilibrium_bond_length(const std::string &p1, const std::string &p2, const FT &v) {
            s_bond_parameters[{p1, p2}].value = v * get_input_length_unit();
        }

        static void set_bond_length_force_constant(const std::string &p1, const std::string &p2, const FT &v) {
            s_bond_parameters[{p1, p2}].k = v * get_input_molar_energy_unit() / get_input_length_unit() / get_input_length_unit();
        }

        static void set_equilibrium_bond_angle(const std::string &p1, const std::string &p2, const std::string &p3, const FT &v) {
            s_bond_angle_parameters[{p1, p2, p3}].value = v * get_input_angle_unit();
        }

        static void set_bond_angle_force_constant(const std::string &p1, const std::string &p2, const std::string &p3, const FT &v) {
            s_bond_angle_parameters[{p1, p2, p3}].k = v * get_input_molar_energy_unit() / UnitSystemTraits::radians / UnitSystemTraits::radians;
        }

        static void set_equilibrium_Urey_Bradley(const std::string &p1, const std::string &p2, const std::string &p3, const FT &v) {
            s_Urey_Bradley_parameters[{p1, p2, p3}].value = v * get_input_length_unit();
        }

        static void set_Urey_Bradley_force_constant(const std::string &p1, const std::string &p2, const std::string &p3, const FT &v) {
            s_Urey_Bradley_parameters[{p1, p2, p3}].k = v * get_input_molar_energy_unit() / get_input_length_unit() / get_input_length_unit();
        }

        static void set_equilibrium_torsion_angle(const std::string &p1, const std::string &p2, const std::string &p3, const std::string &p4, unsigned n, const FT &v) {
            s_torsion_angle_terms[{p1, p2, p3, p4}][n].phase = v * get_input_angle_unit();
        }

        static void set_torsion_angle_force_constant(const std::string &p1, const std::string &p2, const std::string &p3, const std::string &p4, unsigned n, const FT &v) {
            s_torsion_angle_terms[{p1, p2, p3, p4}][n].k = v * get_input_molar_energy_unit();
        }


        static void set_dihedral_coefficient(unsigned ss_rep, unsigned num_coeff, const FT &v) {
            while (ss_rep >= s_dihedral_coefficients.size())
                s_dihedral_coefficients.push_back(std::vector<Molar_energy_quantity>(4, 0));
            s_dihedral_coefficients[ss_rep][num_coeff] = v * get_input_molar_energy_unit();
        }

        static void set_Lennard_Jones_attractive_constant(const std::string &p1, const std::string &p2, const FT &v) {
            auto u2 = get_input_length_unit() * get_input_length_unit();
            s_Lennard_Jones_attractive_constants[{p1, p2}] = v * u2 * u2 * u2;
        }

        static void set_Lennard_Jones_repulsive_constant(const std::string &p1, const std::string &p2, const FT &v) {
            auto u2 = get_input_length_unit() * get_input_length_unit();
            auto u6 = u2 * u2 * u2;
            s_Lennard_Jones_repulsive_constants[{p1, p2}] = v * u6 * u6;
        }

        static void set_Lennard_Jones_epsilon_constant(unsigned index, const FT &v) { s_Lennard_Jones_epsilon_constants[index] = v * get_input_molar_energy_unit(); }

        static void set_Lennard_Jones_sigma_constant(unsigned index, const FT &v) { s_Lennard_Jones_sigma_constants[index] = v * get_input_length_unit(); }

        static void set_Lennard_Jones_epsilon14_constant(unsigned index, const FT &v) { s_Lennard_Jones_epsilon14_constants[index] = v * get_input_molar_energy_unit(); }

        static void set_Lennard_Jones_sigma14_constant(unsigned index, const FT &v) { s_Lennard_Jones_sigma14_constants[index] = v * get_input_length_unit(); }

        static void set_Lennard_Jones_pair_fix(const std::string &p1, const std::string &p2, const FT &sigma, const FT &epsilon) {
            s_Lennard_Jones_pair_fixes[{std::min(p1, p2), std::max(p1, p2)}] = std::make_pair(sigma * get_input_length_unit(), epsilon * get_input_molar_energy_unit());
        }

        static void set_fudge_LJ_constant(const FT &v) { s_fudge_LJ_constant = v; }

        static void set_fudge_LJ14_constant(const FT &v) { s_fudge_LJ14_constant = v; }

        static void set_electrostatic_charge(unsigned index, const FT &v) { s_electrostatic_charges[index] = v * get_input_charge_unit(); }

        static void set_fudge_QQ_constant(const FT &v) { s_fudge_QQ_constant = v; }

        static void set_fudge_QQ14_constant(const FT &v) { s_fudge_QQ14_constant = v; }

        //! @}
        //! \name Mandatory Requirements
        //! @{

        //! \copydoc SBL::IO::Loader_base::add_options
        boost::program_options::options_description add_options(void) override {
            boost::program_options::options_description options("Force Fields Parameters loader");
            auto flag = [](bool *b) { return boost::program_options::value<bool>(b)->default_value(false)->implicit_value(true); };
            auto add = options.add_options();
            add("ff-parameters-filename", boost::program_options::value<std::string>(&Self::s_file_name), "Force Fields parameters file name.");
            add("ff-length-in-nanometer", flag(&Self::s_is_nanometer), "Metric parameters specified in nanometer.");
            add("ff-energy-in-kilojoule", flag(&Self::s_is_kilojoule), "Energy parameters specified in kilojoule.");
            add("ff-angle-in-degree", flag(&Self::s_is_degree), "Angle parameters specified in degree.");
            add("ff-charge-in-coulomb", flag(&Self::s_is_coulomb), "Electric charge parameters specified in coulomb.");
            add("ff-nonbonded-ignore_angles", flag(&Self::s_ignore_1_3_interactions), "Ignore 1-3 interactions when visiting pairs of particles.");
            return options;
        }

        //! Whether a force field is loaded (by this loader or another one: the tables are static)
        bool is_loaded() const { return !s_loaded_file_name.empty(); }

        //! \copydoc SBL::IO::Loader_base::load
        //! A program reads one force field: the tables are static, and a second force field (or the same
        //! file with other units) would be mixed with the first one. Loading it throws; loading the same
        //! file again with the same units does nothing.
        bool load(unsigned verbose = 0, std::ostream &out = std::cout) override {
            const std::array<bool, 4> units = {s_is_nanometer, s_is_kilojoule, s_is_degree, s_is_coulomb};
            const std::string file = boost::filesystem::weakly_canonical(s_file_name).string();
            if (!s_loaded_file_name.empty()) {
                if (file != s_loaded_file_name || units != s_loaded_units)
                    throw std::runtime_error("Potential_energy_parameters: the force field " + s_loaded_file_name + " is already loaded, a program reads one force field only (cannot load " + file + (file == s_loaded_file_name ? " with other units)" : ")"));
                return true;
            }
            if (verbose > 0)
                out << "Force Field Parameters Loader statistics :" << std::endl;
            parse_force_field(verbose, out);
            s_loaded_file_name = file;
            s_loaded_units = units;
            return true;
        }

        //! \copydoc SBL::IO::Loader_base::check_options
        bool check_options(std::string &message) const override {
            if (s_file_name.compare("") == 0) {
                message = "Error:  You have to provide an input file name.";
                return false;
            }
            std::ifstream in(s_file_name.c_str());
            if (!in.is_open()) {
                message = "Error: Cannot open " + s_file_name + " .";
                return false;
            }
            return true;
        }

        //! \copydoc SBL::IO::Loader_base::get_output_prefix
        std::string get_output_prefix(void) const override {
            return "_parameters_filename_" + boost::filesystem::path(s_file_name).stem().string() + "_";
        }

        //! \copydoc SBL::IO::Loader_base::get_name
        std::string get_name(void) const override { return "SBL::IO::T_Potential_energy_parameters_loader"; }

        static void set_file_name(const std::string &file_name) { s_file_name = file_name; }

        //! The force field parameters file name (option --ff-parameters-filename)
        static const std::string &get_file_name() { return s_file_name; }

        //! Set a multiplicative factor for changing the metric unit of the force field.
        static void set_is_nanometer(bool is_nanometer) { s_is_nanometer = is_nanometer; }

        //! Set a multiplicative factor for changing the force constant unit of the force field.
        static void set_is_kilojoule(bool is_kilojoule) { s_is_kilojoule = is_kilojoule; }

        //! If true, angles are assumed to be expressed in degree rather than radian.
        static void set_is_degree(bool is_degree) { s_is_degree = is_degree; }

        //! If true, electric charge are assumed to be expressed in coulombs rather than q-electron.
        static void set_is_coulomb(bool is_coulomb) { s_is_coulomb = is_coulomb; }

        //! When using a non-bonded visitor with a threshold, one can ignore 1_3 interactions here.
        static void set_ignore_1_3_interactions(bool ignore_angles) { s_ignore_1_3_interactions = ignore_angles; }

        static bool ignore_1_3_interactions(void) { return s_ignore_1_3_interactions; }

        //! Amber: a file of OpenMM (amber-ff14sb.xml), in nanometers, kJ/mol, radians and elementary charges;
        //! the 1-3 pairs are excluded from the non-bonded terms.
        static void set_parameters_amber(void) { set_settings(true, true, false, true, true); }

        //! CHARMM: the file of OpenMM (charmm36.xml), in nanometers, kJ/mol, radians and elementary charges;
        //! the 1-3 pairs are excluded from the non-bonded terms (the Urey-Bradley term, a bonded term, is
        //! computed on them); the atoms of the amino acids take their PDB names (s_charmm_atom_names).
        static void set_parameters_charmm(void) { set_settings(true, true, false, true, true, true); }

        //! BLN: bln69.xml, in angstroms, kcal/mol and radians, without charges; the 1-3 pairs are counted.
        static void set_parameters_BLN(void) { set_settings(false, false, false, false, false); }

        //! Martini: martini.xml, in angstroms, kcal/mol and degrees; the 1-3 pairs are counted.
        static void set_parameters_Martini(void) { set_settings(false, false, true, false, false); }

        //! @}
        //! \name Look-up of the parameters of tuples of particles
        //! @{

        //! The name under which the force field types the particle p: "RESIDUE-ATOM". A cysteine whose SG is
        //! bonded to the SG of another cysteine (disulfide bond) is typed as CYX (NCYX, CCYX at the ends), the
        //! residue of the force fields for these cysteines (OpenMM chooses it from the bonds); the covalent
        //! structure keeps the name CYS, which other packages read.
        static std::string get_particle_type(const CovalentStructure &C, Particle_rep p) {
            typedef SBL::CSB::T_Particle_info_traits<typename CovalentStructure::Particle_info> Info_traits;
            std::string residue = Info_traits::residue_name(C.get_graph()[p]);
            if ((residue == "CYS" || residue == "NCYS" || residue == "CCYS") && is_disulfide_cysteine(C, p))
                residue.replace(residue.size() - 3, 3, "CYX");
            return residue + "-" + Info_traits::atom_name(C.get_graph()[p]);
        }

        //! Whether the SG of the residue of p is bonded to another SG (disulfide bond), for the covalent structures
        //! whose particles know their residue (chain, number, insertion code)
        static bool is_disulfide_cysteine(const CovalentStructure &C, Particle_rep p) {
            typedef SBL::CSB::T_Particle_info_traits<typename CovalentStructure::Particle_info> Info_traits;
            const auto &info = C.get_graph()[p];
            if constexpr (requires { Info_traits::chain_identifier(info); Info_traits::residue_sequence_number(info); Info_traits::insertion_code(info); }) {
                const std::pair<bool, Particle_rep> sg = typename Info_traits::Finder()(C, Info_traits::chain_identifier(info), Info_traits::residue_sequence_number(info), Info_traits::insertion_code(info), "SG");
                if (!sg.first)
                    return false;
                for (auto b = C.incident_bonds_begin(sg.second); b != C.incident_bonds_end(sg.second); ++b) {
                    const std::pair<Particle_rep, Particle_rep> ends = C.get_particles(*b);
                    const Particle_rep q = ends.first == sg.second ? ends.second : ends.first;
                    if (Info_traits::atom_name(C.get_graph()[q]) == "SG")
                        return true;
                }
            }
            return false;
        }

        //! Calls f(particles, improper) for each improper dihedral of the structure C, its particles in the
        //! order of its dihedral angle, as OpenMM creates them (forcefield.py, _matchImproper): for each
        //! particle placed in the conformation (in the order of the positions, OpenMM's atom indices) and
        //! each three of its placed bonded particles (in the order of their positions), the central particle
        //! first, the improper of the file matching their classes, the three others in any order: the last
        //! one without wildcard if any, else the first one with wildcards. Each list of impropers
        //! (PeriodicTorsionForce, CustomTorsionForce) gives its own. The order of the particles follows the
        //! rule of the improper:
        //! - "amber": (a2, a3, center, a4), sorted by residue then by index in the residue template, among
        //!   particles of the same type (same element with wildcards); the PeriodicTorsionForce reuses the
        //!   order found for the first impropers of the same types, as OpenMM does;
        //! - "charmm" without wildcard: (center, a2, a3, a4), in the order of the improper of the file;
        //! - "default", and "charmm" with wildcards: (a1, a2, center, a4), a1 and a2 in the order of their
        //!   positions if of the same element, else the carbon, or the heavier, first.
        template <class Function>
        static void for_each_improper(const Covalent_structure &C, Function f) {
            typedef SBL::CSB::T_Particle_info_traits<typename CovalentStructure::Particle_info> Info_traits;

            std::map<int, Particle_rep> particles = get_placed_particles(C);
            auto neighbors = [&](Particle_rep p) { return get_placed_neighbors(C, p); };

            // Class, type, element, mass and residue of a particle (by position)
            struct Particle_data {
                std::string class_name, type, element;
                FT mass = 0;
                unsigned template_index = 0;
                std::tuple<char, int, std::string> residue;
            };
            std::map<int, Particle_data> data;
            auto get_data = [&](int i) -> const Particle_data & {
                typename std::map<int, Particle_data>::iterator it = data.find(i);
                if (it != data.end())
                    return it->second;
                Particle_data &d = data[i];
                const Particle_rep p = particles[i];
                const std::string name = get_particle_type(C, p);
                std::tie(d.class_name, d.type) = get_class_and_type(C, p);
                if (s_name_to_index.count(name)) {
                    d.element = s_named_type_to_element[d.type];
                    d.mass = s_type_to_mass[d.type];
                    d.template_index = s_name_to_template_index[name];
                }
                const auto &info = C.get_graph()[p];
                if constexpr (requires { Info_traits::chain_identifier(info); Info_traits::residue_sequence_number(info); })
                    d.residue = std::make_tuple(Info_traits::chain_identifier(info), Info_traits::residue_sequence_number(info), Info_traits::residue_name(info));
                else
                    d.residue = std::make_tuple(' ', 0, Info_traits::residue_name(info));
                return d;
            };
            // a after b: in a later residue (whose atoms come after in the file), or in the same residue
            // and later in the residue template
            auto later = [&](int a, int b) {
                const Particle_data &da = get_data(a), &db = get_data(b);
                return da.residue != db.residue ? a > b : da.template_index > db.template_index;
            };

            // The particles of the improper matching (t0, t[i2], t[i3], t[i4]), in the order of its rule
            auto order = [&](const Improper_definition &improper, const std::array<int, 4> &t, unsigned i2, unsigned i3, unsigned i4) -> std::array<int, 4> {
                if (improper.ordering == "amber") {
                    int a2 = t[i2], a3 = t[i3], a4 = t[i4];
                    // compared as in OpenMM: the types (elements) of the matched positions, not updated by the swaps
                    const std::string &k2 = improper.has_wildcard ? get_data(t[i2]).element : get_data(t[i2]).type;
                    const std::string &k3 = improper.has_wildcard ? get_data(t[i3]).element : get_data(t[i3]).type;
                    const std::string &k4 = improper.has_wildcard ? get_data(t[i4]).element : get_data(t[i4]).type;
                    if (k2 == k4 && later(a2, a4))
                        std::swap(a2, a4);
                    if (k3 == k4 && later(a3, a4))
                        std::swap(a3, a4);
                    if ((improper.has_wildcard || k2 == k3) && later(a2, a3))
                        std::swap(a2, a3);
                    return {a2, a3, t[0], a4};
                }
                if (improper.ordering == "charmm" && !improper.has_wildcard)
                    return {t[0], t[i2], t[i3], t[i4]};
                int a1 = t[i2], a2 = t[i3];
                const Particle_data &d1 = get_data(a1), &d2 = get_data(a2);
                if (d1.element == d2.element && a1 > a2)
                    std::swap(a1, a2);
                else if (d1.element != "C" && (d2.element == "C" || d1.mass < d2.mass))
                    std::swap(a1, a2);
                return {a1, a2, t[0], t[i4]};
            };

            // The improper of the list matching the candidate t (center first), and the order of its particles
            auto match = [&](const std::vector<Improper_definition> &impropers, const std::array<int, 4> &t, std::array<int, 4> &ordered) -> const Improper_definition * {
                const Improper_definition *matched = NULL;
                auto matches = [&](const std::string &c, int i) { return c == "*" || c == get_data(i).class_name; };
                for (const Improper_definition &improper : impropers) {
                    if (matched != NULL && improper.has_wildcard)
                        continue;
                    if (!matches(improper.classes[0], t[0]))
                        continue;
                    std::array<unsigned, 3> permutation = {1, 2, 3};
                    do {
                        if (matches(improper.classes[1], t[permutation[0]]) && matches(improper.classes[2], t[permutation[1]]) && matches(improper.classes[3], t[permutation[2]])) {
                            ordered = order(improper, t, permutation[0], permutation[1], permutation[2]);
                            matched = &improper;
                            break;
                        }
                    } while (std::next_permutation(permutation.begin(), permutation.end()));
                }
                return matched;
            };

            // PeriodicTorsionForce: the order found for the types of a candidate is reused for the next
            // candidates of the same types (OpenMM's cache): the indices in the candidate, NULL if no improper
            std::map<std::array<std::string, 4>, std::pair<const Improper_definition *, std::array<unsigned, 4>>> cache;
            for (const auto &[i, p] : particles) {
                const std::vector<int> bonded = neighbors(p);
                for (std::size_t j = 0; j < bonded.size(); j++)
                    for (std::size_t k = j + 1; k < bonded.size(); k++)
                        for (std::size_t l = k + 1; l < bonded.size(); l++) {
                            const std::array<int, 4> t = {i, bonded[j], bonded[k], bonded[l]};
                            std::array<int, 4> ordered;
                            const std::array<std::string, 4> types = {get_data(t[0]).type, get_data(t[1]).type, get_data(t[2]).type, get_data(t[3]).type};
                            typename std::map<std::array<std::string, 4>, std::pair<const Improper_definition *, std::array<unsigned, 4>>>::iterator it = cache.find(types);
                            if (it == cache.end()) {
                                const Improper_definition *improper = match(s_periodic_improper_definitions, t, ordered);
                                std::array<unsigned, 4> indices = {};
                                for (unsigned a = 0; improper != NULL && a < 4; a++)
                                    indices[a] = std::find(t.begin(), t.end(), ordered[a]) - t.begin();
                                it = cache.emplace(types, std::make_pair(improper, indices)).first;
                            }
                            if (it->second.first != NULL)
                                f(std::array<Particle_rep, 4>{particles[t[it->second.second[0]]], particles[t[it->second.second[1]]], particles[t[it->second.second[2]]], particles[t[it->second.second[3]]]}, *it->second.first);
                            const Improper_definition *improper = match(s_harmonic_improper_definitions, t, ordered);
                            if (improper != NULL)
                                f(std::array<Particle_rep, 4>{particles[ordered[0]], particles[ordered[1]], particles[ordered[2]], particles[ordered[3]]}, *improper);
                        }
            }
        }

        //! Calls f(particles, cmap) for each CMAP pair of dihedrals of the structure C (phi = particles 0-1-2-3,
        //! psi = 1-2-3-4), as OpenMM creates them (forcefield.py, CMAPTorsionGenerator): the proper dihedrals
        //! a-b-c-d of placed particles, oriented so that the position of a is lower than that of d, extended
        //! by a particle bonded to a (before a) or to d (after d), give the chains of five particles; a chain
        //! takes the first CMAP definition without wildcard matching its types in either direction, else the
        //! first one with wildcards. The particles stay in the order of the chain, even when the definition
        //! matches it reversed.
        template <class Function>
        static void for_each_cmap_pair(const Covalent_structure &C, Function f) {
            if (s_cmap_definitions.empty())
                return;
            const std::map<int, Particle_rep> particles = get_placed_particles(C);
            std::map<int, std::vector<int>> neighbors;
            std::map<int, std::pair<std::string, std::string>> classes_and_types;
            for (const auto &[i, p] : particles) {
                neighbors[i] = get_placed_neighbors(C, p);
                classes_and_types[i] = get_class_and_type(C, p);
            }

            // The proper dihedrals (a, b, c, d), a < d, of four distinct particles
            std::set<std::array<int, 4>> propers;
            for (const auto &[b, bonded_b] : neighbors)
                for (int c : bonded_b)
                    for (int a : bonded_b)
                        if (a != c)
                            for (int d : neighbors[c])
                                if (d != b && d != a)
                                    propers.insert(a < d ? std::array<int, 4>{a, b, c, d} : std::array<int, 4>{d, c, b, a});
            // The chains of five particles
            std::set<std::array<int, 5>> chains;
            for (const std::array<int, 4> &t : propers) {
                for (int x : neighbors[t[0]])
                    if (x != t[1])
                        chains.insert({x, t[0], t[1], t[2], t[3]});
                for (int y : neighbors[t[3]])
                    if (y != t[2])
                        chains.insert({t[0], t[1], t[2], t[3], y});
            }

            auto matches = [&](const Cmap_particle &particle, int i) {
                return particle.name == "*" || particle.name == (particle.is_class ? classes_and_types[i].first : classes_and_types[i].second);
            };
            for (const std::array<int, 5> &chain : chains) {
                const Cmap_definition *match = NULL;
                for (const Cmap_definition &definition : s_cmap_definitions) {
                    bool forward = true, backward = true;
                    for (unsigned i = 0; i < 5; i++) {
                        forward = forward && matches(definition.particles[i], chain[i]);
                        backward = backward && matches(definition.particles[4 - i], chain[i]);
                    }
                    if (!forward && !backward)
                        continue;
                    if (match == NULL || !definition.has_wildcard)
                        match = &definition;
                    if (!definition.has_wildcard)
                        break;
                }
                if (match != NULL)
                    f(std::array<Particle_rep, 5>{particles.at(chain[0]), particles.at(chain[1]), particles.at(chain[2]), particles.at(chain[3]), particles.at(chain[4])}, *match);
            }
        }

    private:
        //! The particles of C placed in the conformation, by position (the atom indices of OpenMM)
        static std::map<int, Particle_rep> get_placed_particles(const Covalent_structure &C) {
            std::map<int, Particle_rep> particles;
            for (auto it = C.particles_begin(); it != C.particles_end(); ++it)
                if (C.get_particle_linearPosition(*it) >= 0)
                    particles[C.get_particle_linearPosition(*it)] = *it;
            return particles;
        }

        //! The positions of the placed particles bonded to p, in increasing order
        static std::vector<int> get_placed_neighbors(const Covalent_structure &C, Particle_rep p) {
            std::vector<int> v;
            for (auto b = C.incident_bonds_begin(p); b != C.incident_bonds_end(p); ++b)
                if (C.get_particle_linearPosition(C.get_particles(*b).second) >= 0)
                    v.push_back(C.get_particle_linearPosition(C.get_particles(*b).second));
            std::sort(v.begin(), v.end());
            return v;
        }

        //! The class and the type of the particle p: "?RESIDUE-ATOM" and "" if its name has no type
        static std::pair<std::string, std::string> get_class_and_type(const Covalent_structure &C, Particle_rep p) {
            const std::string name = get_particle_type(C, p);
            typename Name_to_index_map::const_iterator it = s_name_to_index.find(name);
            if (it == s_name_to_index.end())
                return {"?" + name, ""};
            return {s_index_to_type[it->second], s_index_to_type_name[it->second]};
        }

        static void set_settings(bool is_nanometer, bool is_kilojoule, bool is_degree, bool is_coulomb, bool ignore_1_3_interactions, bool charmm_atom_names = false) {
            s_is_nanometer = is_nanometer;
            s_is_kilojoule = is_kilojoule;
            s_is_degree = is_degree;
            s_is_coulomb = is_coulomb;
            s_ignore_1_3_interactions = ignore_1_3_interactions;
            s_charmm_atom_names = charmm_atom_names;
        }

        static std::string make_particle_type(const std::string &res_name, const std::string &atom_name) { return res_name + "-" + atom_name; }

        //! The classes of the particles, false if the name of one of them has no type
        template <std::size_t N>
        static bool get_classes(const Covalent_structure &C, const std::array<Particle_rep, N> &particles, std::array<std::string, N> &classes) {
            for (std::size_t i = 0; i < N; i++) {
                typename Name_to_index_map::const_iterator it = s_name_to_index.find(get_particle_type(C, particles[i]));
                if (it == s_name_to_index.end())
                    return false;
                classes[i] = s_index_to_type[it->second];
            }
            return true;
        }

        //! The entries of the map matching the classes, with at each position the class or the wildcard,
        //! each with its number of wildcards. Order: the class before the wildcard, the first position
        //! varying the slowest.
        template <std::size_t N, class Value>
        static void find_entries(const std::array<std::string, N> &classes, const Tuple_map<N, Value> &map, std::vector<std::pair<const Value *, unsigned>> &entries) {
            std::array<std::string, N> key;
            for (unsigned mask = 0; mask < (1u << N); mask++) {
                unsigned number_of_wildcards = 0;
                for (std::size_t i = 0; i < N; i++) {
                    const bool wildcard = (mask >> (N - 1 - i)) & 1u;
                    key[i] = wildcard ? "*" : classes[i];
                    number_of_wildcards += wildcard;
                }
                typename Tuple_map<N, Value>::const_iterator it = map.find(key);
                if (it != map.end())
                    entries.push_back(std::make_pair(&it->second, number_of_wildcards));
            }
        }

        //! The entry of the tuple p1-...-pN, which is also the tuple pN-...-p1: the entry with the fewest
        //! wildcards in either order, p1-...-pN first on a tie; NULL if none. OpenMM also prefers the
        //! entries without wildcards, in either order. The bonds and angles are stored with their end
        //! classes in increasing order (parse_force_field_harmonic_bond_force...), so that a tuple without
        //! wildcards matches in one order at most.
        template <std::size_t N, class Value>
        static const Value *find_best_parameter(const Covalent_structure &C, const std::array<Particle_rep, N> &particles, const Tuple_map<N, Value> &map) {
            std::array<std::string, N> classes;
            if (!get_classes(C, particles, classes))
                return NULL;
            std::vector<std::pair<const Value *, unsigned>> entries;
            find_entries(classes, map, entries);
            std::reverse(classes.begin(), classes.end());
            find_entries(classes, map, entries);
            const Value *best = NULL;
            unsigned best_number_of_wildcards = N + 1;
            for (const auto &[value, number_of_wildcards] : entries)
                if (number_of_wildcards < best_number_of_wildcards) {
                    best = value;
                    best_number_of_wildcards = number_of_wildcards;
                }
            return best;
        }

        //! The value of the entry, 0 if none
        template <class Entry, class Member>
        static auto value_or_zero(const Entry *entry, Member member) -> std::decay_t<decltype(entry->*member)> {
            if (entry == NULL)
                return 0;
            return entry->*member;
        }

        //! @}
        //! \name XML Parser
        //! @{

        static bool has_key(rapidxml::xml_node<> *node, const std::string &key) { return node->first_attribute(key.c_str()) != NULL; }

        static std::string get_value(rapidxml::xml_node<> *node, const std::string &key) {
            rapidxml::xml_attribute<> *attribute = node->first_attribute(key.c_str());
            if (attribute == NULL)
                throw std::runtime_error("Potential_energy_parameters: no attribute " + key + " in an element " + node->name() + " of " + s_file_name);
            return std::string(attribute->value());
        }

        static std::string get_value(rapidxml::xml_node<> *node, const std::string &key, std::string) { return get_value(node, key); }

        static int get_value(rapidxml::xml_node<> *node, const std::string &key, int) { return atoi(get_value(node, key).c_str()); }

        static FT get_value(rapidxml::xml_node<> *node, const std::string &key, FT) { return atof(get_value(node, key).c_str()); }

        static FT get_rational_value(rapidxml::xml_node<> *node, const std::string &key, FT) { return to_rational(get_value(node, key)); }

        static FT to_rational(const std::string &value) {
            std::istringstream iss(value);
            CGAL::Gmpq q;
            iss >> q;
            return CGAL::to_double(q);
        }

        //! Whether an atom type is an integer (SBL layout) rather than a name (recent OpenMM layout).
        static bool is_integer_type(const std::string &type) { return !type.empty() && type.find_first_not_of("0123456789") == std::string::npos; }

        //! The class of the i-th particle of a bonded parameter: the attribute class\<i\>, or the class
        //! of the named type type\<i\> (recent OpenMM layout); "*" for a wildcard (""). A type the file does
        //! not define (CHARMM: the ions, defined in another file of OpenMM) gets the class "?type", which
        //! no particle has: its parameters are ignored, as OpenMM does.
        static std::string get_class(rapidxml::xml_node<> *node, unsigned i) {
            const std::string class_key = "class" + std::to_string(i), type_key = "type" + std::to_string(i);
            std::string c;
            if (has_key(node, class_key))
                c = get_value(node, class_key);
            else if (has_key(node, type_key)) {
                const std::string type = get_value(node, type_key);
                if (!type.empty()) {
                    typename std::map<std::string, std::string>::const_iterator it = s_named_type_to_class.find(type);
                    c = it == s_named_type_to_class.end() ? "?" + type : it->second;
                }
            } else
                throw std::runtime_error(std::string("Potential_energy_parameters: no ") + class_key + " nor " + type_key + " in " + node->name());
            return c.empty() ? "*" : c;
        }

        //! Calls f(child, name) on each child element of the node
        template <class Function>
        static void for_each_element(rapidxml::xml_node<> *node, Function f) {
            for (rapidxml::xml_node<> *cur_node = node->first_node(); cur_node; cur_node = cur_node->next_sibling())
                if (cur_node->type() == rapidxml::node_element)
                    f(cur_node, std::string(cur_node->name()));
        }

        //! Reads the force field file, and the files it includes (\<Include file="..."/\>, a path relative to the
        //! including file, e.g. amber14-all.xml of OpenMM, which includes protein.ff14SB.xml, DNA.OL15.xml...), as
        //! OpenMM does: the file, then the files it includes, each file once; each section (types, residues, then
        //! forces) is read from all the files.
        static void parse_force_field(unsigned verbose, std::ostream &out) {
            // The documents keep their file in memory: rapidxml parses in place
            std::vector<std::unique_ptr<rapidxml::file<>>> files;
            std::vector<std::unique_ptr<rapidxml::xml_document<>>> documents;
            std::vector<rapidxml::xml_node<> *> roots;
            std::vector<std::string> file_names = {s_file_name}, canonical_names = {boost::filesystem::weakly_canonical(s_file_name).string()};
            for (std::size_t i = 0; i < file_names.size(); i++) {
                if (verbose > 0)
                    out << "-- Reading " << file_names[i] << std::endl;
                files.push_back(std::make_unique<rapidxml::file<>>(file_names[i].c_str()));
                documents.push_back(std::make_unique<rapidxml::xml_document<>>());
                documents.back()->parse<0>(files.back()->data());
                rapidxml::xml_node<> *root = documents.back()->first_node();
                if (root == NULL || root->type() != rapidxml::node_element || std::string(root->name()) != "ForceField")
                    continue;
                roots.push_back(root);
                for_each_element(root, [&](rapidxml::xml_node<> *cur_node, const std::string &name) {
                    if (name != "Include")
                        return;
                    const boost::filesystem::path included = boost::filesystem::path(file_names[i]).parent_path() / get_value(cur_node, "file");
                    if (!boost::filesystem::is_regular_file(included))
                        throw std::runtime_error("Potential_energy_parameters: the file " + included.string() + " included by " + file_names[i] + " does not exist");
                    const std::string canonical = boost::filesystem::weakly_canonical(included).string();
                    if (std::find(canonical_names.begin(), canonical_names.end(), canonical) == canonical_names.end()) {
                        file_names.push_back(included.string());
                        canonical_names.push_back(canonical);
                    }
                });
            }
            parse_force_field_parameter_type(roots, verbose, out);
        }

        //! A residue of the file: its atoms (name, type, charge, "" if none), the bonds between them (recent
        //! OpenMM layout) and the patches it allows
        struct Residue_template {
            std::vector<std::array<std::string, 3>> atoms;
            std::vector<std::array<std::string, 2>> bonds;
            std::vector<std::string> patches;
        };

        //! An operation of a patch on the atoms of a residue: ChangeAtom, AddAtom or RemoveAtom, then the
        //! name, type and charge of the atom ("" if none)
        typedef std::array<std::string, 4> Patch_operation;

        //! Calls f(child, name) on each child element of each root, the roots in order
        template <class Function>
        static void for_each_element(const std::vector<rapidxml::xml_node<> *> &roots, Function f) {
            for (rapidxml::xml_node<> *root : roots)
                for_each_element(root, f);
        }

        static void parse_force_field_parameter_type(const std::vector<rapidxml::xml_node<> *> &root, unsigned verbose, std::ostream &out) {
            // First the types and the residues, registered once the patches are read (CHARMM: they build
            // the terminal residues); then the forces, which refer to them. With several files (includes),
            // each of these steps reads all the files.
            std::vector<std::pair<std::string, Residue_template>> residues;
            std::map<std::string, std::vector<Patch_operation>> patches;
            for_each_element(root, [&](rapidxml::xml_node<> *cur_node, const std::string &name) {
                if (verbose > 0)
                    out << "-- Loading " << name << std::endl;
                if (name == "AtomTypes")
                    parse_force_field_atom_types(cur_node);
                else if (name == "SecondaryStructureTypes")
                    parse_force_field_ss_types(cur_node);
                else if (name == "SecondaryStructure")
                    parse_force_field_ss(cur_node);
                else if (name == "Residues")
                    parse_force_field_residues(cur_node, residues);
                else if (name == "Patches")
                    parse_force_field_patches(cur_node, patches);
            });
            register_residues(residues, patches);

            // The LennardJonesForce (CHARMM) after the NonbondedForce, whose sigmas and epsilons it replaces
            for_each_element(root, [&](rapidxml::xml_node<> *cur_node, const std::string &name) {
                if (name == "HarmonicBondForce")
                    parse_force_field_harmonic_bond_force(cur_node);
                else if (name == "UreyBradleyForce")
                    parse_force_field_Urey_Bradley_force(cur_node);
                else if (name == "AmoebaUreyBradleyForce")
                    parse_force_field_amoeba_Urey_Bradley_force(cur_node);
                else if (name == "HarmonicAngleForce")
                    parse_force_field_harmonic_angle_force(cur_node);
                else if (name == "PeriodicTorsionForce")
                    parse_force_field_periodic_torsion_force(cur_node);
                else if (name == "CustomTorsionForce")
                    parse_force_field_custom_torsion_force(cur_node);
                else if (name == "CMAPTorsionForce")
                    parse_force_field_cmap_torsion_force(cur_node);
                else if (name == "NonbondedForce")
                    parse_force_field_non_bonded_force(cur_node);
            });
            for_each_element(root, [&](rapidxml::xml_node<> *cur_node, const std::string &name) {
                if (name == "LennardJonesForce")
                    parse_force_field_Lennard_Jones_force(cur_node);
            });
        }

        static void parse_force_field_atom_types(rapidxml::xml_node<> *a_node) {
            for_each_element(a_node, [&](rapidxml::xml_node<> *cur_node, const std::string &node_name) {
                if (node_name != "Type")
                    return;
                std::string type = get_value(cur_node, "name");
                std::string name = get_value(cur_node, "class", std::string());

                // SBL layout: one integer type per residue atom. Recent OpenMM layout: named types, the
                // integer types are created from the residues (register_residue).
                if (has_key(cur_node, "element"))
                    s_named_type_to_element[type] = get_value(cur_node, "element");
                if (has_key(cur_node, "mass"))
                    s_type_to_mass[type] = get_rational_value(cur_node, "mass", FT());
                if (is_integer_type(type)) {
                    // The CHARMM files of the SBL layout (before October 2026) are in angstroms, kcal/mol and
                    // degrees, and lack charges and 1-4 parameters: refused rather than read with wrong units
                    if (s_charmm_atom_names)
                        throw std::runtime_error("Potential_energy_parameters: " + s_file_name + " is a CHARMM file of the old SBL layout (integer atom types), which set_parameters_charmm does not read: use the charmm36.xml of OpenMM (Molecular_potential_energy/data/charmm36.xml)");
                    s_index_to_type.insert(std::make_pair(atoi(type.c_str()), name));
                    s_index_to_type_name[atoi(type.c_str())] = type;
                } else
                    s_named_type_to_class[type] = name;
            });
        }

        static void parse_force_field_residues(rapidxml::xml_node<> *a_node, std::vector<std::pair<std::string, Residue_template>> &residues) {
            for_each_element(a_node, [&](rapidxml::xml_node<> *res_node, const std::string &node_name) {
                if (node_name != "Residue")
                    return;
                Residue_template residue;
                for_each_element(res_node, [&](rapidxml::xml_node<> *cur_node, const std::string &name) {
                    if (name == "Atom")
                        residue.atoms.push_back({get_value(cur_node, "name"), get_value(cur_node, "type"), has_key(cur_node, "charge") ? get_value(cur_node, "charge") : ""});
                    else if (name == "Bond" && has_key(cur_node, "atomName1"))
                        residue.bonds.push_back({get_value(cur_node, "atomName1"), get_value(cur_node, "atomName2")});
                    else if (name == "AllowPatch")
                        residue.patches.push_back(get_value(cur_node, "name"));
                });
                residues.push_back(std::make_pair(get_value(res_node, "name"), residue));
            });
        }

        //! The patches of one residue (recent OpenMM layout, CHARMM), and the disulfide bond patch DISU of two
        //! cysteines, of which the operations on the first one ("1:"; the same as on the second one) are kept, to
        //! build the cysteine of a disulfide bond (CYX, register_residues). The other patches of several residues
        //! are not read.
        static void parse_force_field_patches(rapidxml::xml_node<> *a_node, std::map<std::string, std::vector<Patch_operation>> &patches) {
            for_each_element(a_node, [&](rapidxml::xml_node<> *patch_node, const std::string &node_name) {
                if (node_name != "Patch")
                    return;
                const std::string patch_name = get_value(patch_node, "name");
                const bool disulfide = patch_name == "DISU";
                if (has_key(patch_node, "residues") && get_value(patch_node, "residues") != "1" && !disulfide)
                    return;
                std::vector<Patch_operation> &operations = patches[patch_name];
                for_each_element(patch_node, [&](rapidxml::xml_node<> *cur_node, const std::string &name) {
                    if (name != "ChangeAtom" && name != "AddAtom" && name != "RemoveAtom")
                        return;
                    std::string atom = get_value(cur_node, "name");
                    if (disulfide) {
                        if (atom.rfind("1:", 0) != 0)
                            return;
                        atom = atom.substr(2);
                    }
                    operations.push_back({name, atom, has_key(cur_node, "type") ? get_value(cur_node, "type") : "",
                                          has_key(cur_node, "charge") ? get_value(cur_node, "charge") : ""});
                });
            });
        }

        //! Registers the residues of the file, and, if it has patches (CHARMM), the terminal residues of
        //! the amino acids: the covalent structures name them N<residue> and C<residue> (e.g. NALA, CALA),
        //! and the force field builds them by patching the residue: NTER, or GLYP and PROP at the N-terminus,
        //! CTER at the C-terminus, among the patches the residue allows. CHARMM: the histidines HSD, HSE
        //! and HSP are also registered as HID, HIE and HIP, the names the covalent structures give to the
        //! histidines of the PDB files (HIS) after their protons. CHARMM: the cysteine of a disulfide bond, CYX,
        //! is CYS patched by DISU (the residue of Amber for these cysteines, get_particle_type).
        static void register_residues(const std::vector<std::pair<std::string, Residue_template>> &file_residues, const std::map<std::string, std::vector<Patch_operation>> &patches) {
            std::vector<std::pair<std::string, Residue_template>> residues = file_residues;
            std::set<std::string> names;
            for (const auto &[name, residue] : residues)
                names.insert(name);
            typename std::map<std::string, std::vector<Patch_operation>>::const_iterator disulfide = patches.find("DISU");
            if (disulfide != patches.end() && names.count("CYS") && !names.count("CYX")) {
                Residue_template cyx = std::find_if(residues.begin(), residues.end(), [](const auto &r) { return r.first == "CYS"; })->second;
                apply_patch("CYX", disulfide->second, cyx);
                residues.push_back(std::make_pair(std::string("CYX"), cyx));
                names.insert("CYX");
            }
            // The atoms of CYX have the PDB names of those of CYS
            auto amino_acid = [](const std::string &name) { return name == "CYX" ? std::string("CYS") : name; };
            static const std::map<std::string, std::string> histidines = {{"HSD", "HID"}, {"HSE", "HIE"}, {"HSP", "HIP"}};
            auto register_as = [&](const std::string &prefix, const std::string &name, const Residue_template &residue) {
                register_residue(prefix + name, residue.atoms, get_pdb_atom_names(amino_acid(name), residue));
                typename std::map<std::string, std::string>::const_iterator it = histidines.find(name);
                if (s_charmm_atom_names && it != histidines.end() && !names.count(prefix + it->second))
                    register_residue(prefix + it->second, residue.atoms, get_pdb_atom_names(name, residue));
            };
            for (const auto &[name, residue] : residues)
                register_as("", name, residue);
            if (patches.empty())
                return;
            const std::array<std::pair<std::string, std::vector<std::string>>, 2> terminal_patches = {
                std::make_pair(std::string("N"), std::vector<std::string>{"NTER", "GLYP", "PROP"}), std::make_pair(std::string("C"), std::vector<std::string>{"CTER"})};
            for (const auto &[name, residue] : residues) {
                if (!is_amino_acid(amino_acid(name)))
                    continue;
                for (const auto &[prefix, candidates] : terminal_patches) {
                    if (names.count(prefix + name))
                        continue;
                    for (const std::string &patch : candidates) {
                        typename std::map<std::string, std::vector<Patch_operation>>::const_iterator it = patches.find(patch);
                        if (it == patches.end() || std::find(residue.patches.begin(), residue.patches.end(), patch) == residue.patches.end())
                            continue;
                        Residue_template terminal = residue;
                        apply_patch(prefix + name, it->second, terminal);
                        register_as(prefix, name, terminal);
                        break;
                    }
                }
            }
        }

        //! The amino acids (CHARMM names of the histidines), whose atoms get their PDB names
        static bool is_amino_acid(const std::string &name) {
            static const std::set<std::string> amino_acids = {"ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HSD", "HSE", "HSP", "ILE",
                                                              "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL"};
            return amino_acids.count(name) > 0;
        }

        static void apply_patch(const std::string &name, const std::vector<Patch_operation> &operations, Residue_template &residue) {
            for (const auto &[operation, atom, type, charge] : operations) {
                auto it = std::find_if(residue.atoms.begin(), residue.atoms.end(), [&](const std::array<std::string, 3> &a) { return a[0] == atom; });
                if (operation == "AddAtom") {
                    if (it != residue.atoms.end())
                        throw std::runtime_error("Potential_energy_parameters: the patch building " + name + " adds the atom " + atom + ", which exists");
                    residue.atoms.push_back({atom, type, charge});
                } else if (it == residue.atoms.end())
                    throw std::runtime_error("Potential_energy_parameters: the patch building " + name + " changes or removes the atom " + atom + ", which does not exist");
                else if (operation == "RemoveAtom")
                    residue.atoms.erase(it);
                else {
                    if (!type.empty())
                        (*it)[1] = type;
                    if (!charge.empty())
                        (*it)[2] = charge;
                }
            }
        }

        //! The PDB name of each atom of an amino acid (or of its terminal residue) whose CHARMM name differs,
        //! if s_charmm_atom_names; residue_name: the name of the amino acid, without the terminal prefix.
        //! HN is H; the hydrogens added by the terminal patches HT1-3 are H1-3 (HN1-2 of PROP: H2-3), OT1
        //! and OT2 are O and OXT; ILE: CD is CD1, its hydrogens HD11-13; SER, CYS: HG1 is HG. The two
        //! hydrogens X1, X2 of a CH2 group (X3 absent) are X3, X2 in the PDB.
        static std::map<std::string, std::string> get_pdb_atom_names(const std::string &residue_name, const Residue_template &residue) {
            std::map<std::string, std::string> pdb_names;
            if (!s_charmm_atom_names || !is_amino_acid(residue_name))
                return pdb_names;

            std::map<std::string, std::string> renamed = {{"HN", "H"}, {"HT1", "H1"}, {"HT2", "H2"}, {"HT3", "H3"}, {"OT1", "O"}, {"OT2", "OXT"}};
            if (residue_name == "PRO")
                renamed.insert({{"HN1", "H2"}, {"HN2", "H3"}});
            else if (residue_name == "ILE")
                renamed.insert({{"CD", "CD1"}, {"HD1", "HD11"}, {"HD2", "HD12"}, {"HD3", "HD13"}});
            else if (residue_name == "SER" || residue_name == "CYS")
                renamed.insert({{"HG1", "HG"}});

            // CH2 groups: the element of each atom, and its bonded atoms
            std::map<std::string, std::string> elements;
            for (const std::array<std::string, 3> &a : residue.atoms) {
                typename std::map<std::string, std::string>::const_iterator it = s_named_type_to_element.find(a[1]);
                elements[a[0]] = it == s_named_type_to_element.end() ? "" : it->second;
            }
            std::map<std::string, std::set<std::string>> neighbors;
            for (const std::array<std::string, 2> &b : residue.bonds)
                if (elements.count(b[0]) && elements.count(b[1])) {
                    neighbors[b[0]].insert(b[1]);
                    neighbors[b[1]].insert(b[0]);
                }

            std::set<std::string> names;
            for (const std::array<std::string, 3> &a : residue.atoms) {
                const std::string &atom = a[0];
                std::string pdb_name = atom;
                typename std::map<std::string, std::string>::const_iterator it = renamed.find(atom);
                if (it != renamed.end())
                    pdb_name = it->second;
                else if (atom.size() > 1 && atom.back() == '1' && elements[atom] == "H") {
                    const std::string stem = atom.substr(0, atom.size() - 1);
                    const std::set<std::string> &bonded = neighbors[atom];
                    if (elements.count(stem + "2") && !elements.count(stem + "3") && bonded.size() == 1 && neighbors[stem + "2"] == bonded &&
                        elements[*bonded.begin()] == "C")
                        pdb_name = stem + "3";
                }
                if (!names.insert(pdb_name).second)
                    throw std::runtime_error("Potential_energy_parameters: two atoms of " + residue_name + " would be named " + pdb_name);
                if (pdb_name != atom)
                    pdb_names[atom] = pdb_name;
            }
            return pdb_names;
        }

        static void parse_force_field_ss_types(rapidxml::xml_node<> *a_node) {
            for_each_element(a_node, [&](rapidxml::xml_node<> *cur_node, const std::string &node_name) {
                if (node_name != "Type")
                    return;
                int index = get_value(cur_node, "name", 0);
                for (unsigned i = 0; i < 4; i++)
                    set_dihedral_coefficient(index, i, get_rational_value(cur_node, "coeff" + std::to_string(i + 1), FT()));
            });
        }

        static void parse_force_field_ss(rapidxml::xml_node<> *a_node) {
            for_each_element(a_node, [&](rapidxml::xml_node<> *cur_node, const std::string &node_name) {
                if (node_name != "Atom")
                    return;
                unsigned pos = get_value(cur_node, "position", 0) - 1;
                int type = get_value(cur_node, "type", 0);
                while (s_secondary_structure.size() <= pos)
                    s_secondary_structure.push_back(0);
                s_secondary_structure[pos] = type;
            });
        }

        //! Registers the atoms of a residue under the names RESIDUE-ATOM, ATOM being the PDB name of pdb_names
        //! if any. Recent OpenMM layout: the atoms of the residue with the same named type and the same charge
        //! share an integer type, whose class is that of the named type.
        static void register_residue(const std::string &res_name, const std::vector<std::array<std::string, 3>> &atoms, const std::map<std::string, std::string> &pdb_names) {
            std::map<std::pair<std::string, std::string>, unsigned> residue_indices;

            unsigned template_index = 0;
            for (const auto &[atom_name, type, charge] : atoms) {
                unsigned atom_index;
                if (is_integer_type(type))
                    atom_index = atoi(type.c_str());
                else {
                    typename std::map<std::string, std::string>::const_iterator it_class = s_named_type_to_class.find(type);
                    if (it_class == s_named_type_to_class.end())
                        throw std::runtime_error("Potential_energy_parameters: unknown atom type " + type + " in residue " + res_name);
                    std::pair<std::string, std::string> key(type, charge.empty() ? "0" : charge);
                    typename std::map<std::pair<std::string, std::string>, unsigned>::const_iterator it = residue_indices.find(key);
                    if (it != residue_indices.end())
                        atom_index = it->second;
                    else {
                        atom_index = s_index_to_type.empty() ? 0 : s_index_to_type.rbegin()->first + 1;
                        residue_indices[key] = atom_index;
                        s_index_to_type.insert(std::make_pair(atom_index, it_class->second));
                        s_index_to_type_name[atom_index] = type;
                        s_named_type_to_indices[type].push_back(atom_index);
                        if (!charge.empty())
                            set_electrostatic_charge(atom_index, to_rational(charge));
                    }
                }
                typename std::map<std::string, std::string>::const_iterator it_name = pdb_names.find(atom_name);
                const std::string name = make_particle_type(res_name, it_name == pdb_names.end() ? atom_name : it_name->second);
                s_name_to_index.insert(std::make_pair(name, atom_index));
                s_name_to_template_index.insert(std::make_pair(name, template_index++));
            }
        }

        static void parse_force_field_harmonic_bond_force(rapidxml::xml_node<> *a_node) {
            for_each_element(a_node, [&](rapidxml::xml_node<> *cur_node, const std::string &node_name) {
                if (node_name != "Bond")
                    return;
                std::string p1 = get_class(cur_node, 1), p2 = get_class(cur_node, 2);
                if (p2 < p1)
                    std::swap(p1, p2);
                set_equilibrium_bond_length(p1, p2, get_rational_value(cur_node, "length", FT()));
                set_bond_length_force_constant(p1, p2, get_rational_value(cur_node, "k", FT()));
            });
        }

        static void parse_force_field_Urey_Bradley_force(rapidxml::xml_node<> *a_node) {
            for_each_element(a_node, [&](rapidxml::xml_node<> *cur_node, const std::string &node_name) {
                if (node_name != "Angle")
                    return;
                std::string p1 = get_class(cur_node, 1), p2 = get_class(cur_node, 2), p3 = get_class(cur_node, 3);
                if (p3 < p1)
                    std::swap(p1, p3);
                FT k = get_rational_value(cur_node, "k", FT());
                set_equilibrium_Urey_Bradley(p1, p2, p3, get_rational_value(cur_node, "b0", FT()));
                set_Urey_Bradley_force_constant(p1, p2, p3, k);
            });
        }

        //! Urey-Bradley terms of the files of OpenMM (CHARMM): k (d - d0)^2, as the term of the SBL
        static void parse_force_field_amoeba_Urey_Bradley_force(rapidxml::xml_node<> *a_node) {
            for_each_element(a_node, [&](rapidxml::xml_node<> *cur_node, const std::string &node_name) {
                if (node_name != "UreyBradley")
                    return;
                std::string p1 = get_class(cur_node, 1), p2 = get_class(cur_node, 2), p3 = get_class(cur_node, 3);
                if (p3 < p1)
                    std::swap(p1, p3);
                set_equilibrium_Urey_Bradley(p1, p2, p3, get_rational_value(cur_node, "d", FT()));
                set_Urey_Bradley_force_constant(p1, p2, p3, get_rational_value(cur_node, "k", FT()));
            });
        }

        //! Harmonic impropers of the files of OpenMM (CHARMM), k (theta - theta0)^2: stored with the force
        //! constant 2k of the harmonic term of the SBL, k/2 (phi - phi0)^2. Other energy expressions are
        //! refused. The rule ordering the particles is "charmm" by default, as in OpenMM.
        static void parse_force_field_custom_torsion_force(rapidxml::xml_node<> *a_node) {
            std::string energy = has_key(a_node, "energy") ? get_value(a_node, "energy") : "";
            energy.erase(std::remove(energy.begin(), energy.end(), ' '), energy.end());
            if (energy != "k*(theta-theta0)^2")
                throw std::runtime_error("Potential_energy_parameters: CustomTorsionForce with the energy " + energy + " is not supported (only k*(theta-theta0)^2)");
            const std::string ordering = has_key(a_node, "ordering") ? get_value(a_node, "ordering") : "charmm";
            for_each_element(a_node, [&](rapidxml::xml_node<> *cur_node, const std::string &node_name) {
                if (node_name != "Improper")
                    return;
                Improper_definition improper = make_improper_definition(cur_node, ordering);
                improper.harmonic.value = get_rational_value(cur_node, "theta0", FT()) * get_input_angle_unit();
                improper.harmonic.k = 2 * get_rational_value(cur_node, "k", FT()) * get_input_molar_energy_unit() / UnitSystemTraits::radians / UnitSystemTraits::radians;
                s_harmonic_improper_definitions.push_back(improper);
            });
        }

        static void parse_force_field_harmonic_angle_force(rapidxml::xml_node<> *a_node) {
            for_each_element(a_node, [&](rapidxml::xml_node<> *cur_node, const std::string &node_name) {
                if (node_name != "Angle")
                    return;
                std::string p1 = get_class(cur_node, 1), p2 = get_class(cur_node, 2), p3 = get_class(cur_node, 3);
                if (p3 < p1)
                    std::swap(p1, p3);
                set_equilibrium_bond_angle(p1, p2, p3, get_rational_value(cur_node, "angle", FT()));
                set_bond_angle_force_constant(p1, p2, p3, get_rational_value(cur_node, "k", FT()));
            });
        }

        //! The proper dihedrals, and the improper ones, whose rule ordering the particles is that of the
        //! attribute ordering ("default" if none, as in OpenMM)
        static void parse_force_field_periodic_torsion_force(rapidxml::xml_node<> *a_node) {
            const std::string ordering = has_key(a_node, "ordering") ? get_value(a_node, "ordering") : "default";
            for_each_element(a_node, [&](rapidxml::xml_node<> *cur_node, const std::string &node_name) {
                if (node_name != "Proper" && node_name != "Improper")
                    return;
                std::string p1 = get_class(cur_node, 1), p2 = get_class(cur_node, 2), p3 = get_class(cur_node, 3), p4 = get_class(cur_node, 4);
                Improper_definition improper = make_improper_definition(cur_node, ordering);
                // periodicity1, phase1, k1, then periodicity2... : the first term is read even without periodicity1
                unsigned n = 1;
                do {
                    const std::string suffix = std::to_string(n);
                    int periodicity = get_value(cur_node, "periodicity" + suffix, int());
                    FT phase = get_rational_value(cur_node, "phase" + suffix, FT());
                    FT k = get_rational_value(cur_node, "k" + suffix, FT());
                    if (node_name == "Proper") {
                        set_equilibrium_torsion_angle(p1, p2, p3, p4, periodicity, phase);
                        set_torsion_angle_force_constant(p1, p2, p3, p4, periodicity, k);
                    } else {
                        improper.periodic_terms[periodicity].phase = phase * get_input_angle_unit();
                        improper.periodic_terms[periodicity].k = k * get_input_molar_energy_unit();
                    }
                    n++;
                } while (has_key(cur_node, "periodicity" + std::to_string(n)));
                if (node_name == "Improper")
                    s_periodic_improper_definitions.push_back(improper);
            });
        }

        //! An improper dihedral without parameters: its classes (class1, the central particle, first)
        static Improper_definition make_improper_definition(rapidxml::xml_node<> *node, const std::string &ordering) {
            if (ordering != "amber" && ordering != "charmm" && ordering != "default")
                throw std::runtime_error("Potential_energy_parameters: the ordering " + ordering + " of the improper dihedrals is not supported (amber, charmm or default)");
            Improper_definition improper;
            for (unsigned i = 0; i < 4; i++) {
                improper.classes[i] = get_class(node, i + 1);
                improper.has_wildcard = improper.has_wildcard || improper.classes[i] == "*";
            }
            improper.ordering = ordering;
            return improper;
        }

        //! The CMAP grids and definitions of the files of OpenMM (CHARMM, ff19SB), as OpenMM reads them: the
        //! grid index of a Torsion is relative to the grids of its CMAPTorsionForce; a particle is a type
        //! (typeN, "" for any), or all the types of a class (classN, "" for any); a definition with an
        //! unknown type or class is ignored (CHARMM: types defined in other files of OpenMM).
        static void parse_force_field_cmap_torsion_force(rapidxml::xml_node<> *a_node) {
            const unsigned first_grid = s_cmap_grids.size();
            std::set<std::string> classes;
            for (const auto &[index, c] : s_index_to_type)
                classes.insert(c);
            for (const auto &[type, c] : s_named_type_to_class)
                classes.insert(c);
            for_each_element(a_node, [&](rapidxml::xml_node<> *cur_node, const std::string &node_name) {
                if (node_name == "Map") {
                    Cmap_grid grid;
                    std::istringstream iss(std::string(cur_node->value()));
                    std::string value;
                    while (iss >> value)
                        grid.energies.push_back(to_rational(value) * get_input_molar_energy_unit());
                    while ((grid.size + 1) * (grid.size + 1) <= grid.energies.size())
                        grid.size++;
                    if (grid.size == 0 || grid.size * grid.size != grid.energies.size())
                        throw std::runtime_error("Potential_energy_parameters: a CMAP grid of " + std::to_string(grid.energies.size()) + " values is not square");
                    grid.coefficients = compute_cmap_coefficients(grid.size, grid.energies);
                    s_cmap_grids.push_back(grid);
                } else if (node_name == "Torsion") {
                    Cmap_definition definition;
                    definition.grid = first_grid + get_value(cur_node, "map", int());
                    for (unsigned i = 0; i < 5; i++) {
                        const std::string class_key = "class" + std::to_string(i + 1), type_key = "type" + std::to_string(i + 1);
                        Cmap_particle &particle = definition.particles[i];
                        if (has_key(cur_node, class_key)) {
                            particle.name = get_value(cur_node, class_key);
                            if (!particle.name.empty() && !classes.count(particle.name))
                                return;
                        } else if (has_key(cur_node, type_key)) {
                            particle.is_class = false;
                            particle.name = get_value(cur_node, type_key);
                            if (!particle.name.empty() && !s_named_type_to_class.count(particle.name) && !(is_integer_type(particle.name) && s_index_to_type.count(atoi(particle.name.c_str()))))
                                return;
                        } else
                            return;
                        if (particle.name.empty())
                            particle.name = "*";
                        definition.has_wildcard = definition.has_wildcard || particle.name == "*";
                    }
                    s_cmap_definitions.push_back(definition);
                }
            });
            for (const Cmap_definition &definition : s_cmap_definitions)
                if (definition.grid >= s_cmap_grids.size())
                    throw std::runtime_error("Potential_energy_parameters: a CMAP Torsion refers to the grid " + std::to_string(definition.grid) + ", which does not exist");
        }

        //! The derivative at each knot x_k = 2 pi k / n of the periodic cubic spline through the n values y
        //! (y_n = y_0), as OpenMM's SplineFitter: the second derivatives m solve the cyclic system
        //! (m_{k-1} + 4 m_k + m_{k+1}) h / 6 = (y_{k+1} - 2 y_k + y_{k-1}) / h, and the derivative at x_k is
        //! (y_{k+1} - y_k) / h - h (2 m_k + m_{k+1}) / 6.
        static std::vector<FT> get_periodic_spline_derivatives(const std::vector<FT> &y) {
            const std::size_t n = y.size();
            const FT h = 2 * CGAL_PI / n;
            // The cyclic tridiagonal system, by Gaussian elimination of the dense matrix (n = 24)
            std::vector<std::vector<FT>> a(n, std::vector<FT>(n + 1, 0));
            for (std::size_t k = 0; k < n; k++) {
                a[k][(k + n - 1) % n] += h / 6;
                a[k][k] += 4 * h / 6;
                a[k][(k + 1) % n] += h / 6;
                a[k][n] = (y[(k + 1) % n] - 2 * y[k] + y[(k + n - 1) % n]) / h;
            }
            for (std::size_t c = 0; c < n; c++) {
                std::size_t pivot = c;
                for (std::size_t r = c + 1; r < n; r++)
                    if (std::abs(a[r][c]) > std::abs(a[pivot][c]))
                        pivot = r;
                std::swap(a[c], a[pivot]);
                for (std::size_t r = 0; r < n; r++)
                    if (r != c && a[r][c] != 0) {
                        const FT f = a[r][c] / a[c][c];
                        for (std::size_t k = c; k <= n; k++)
                            a[r][k] -= f * a[c][k];
                    }
            }
            std::vector<FT> m(n), derivatives(n);
            for (std::size_t k = 0; k < n; k++)
                m[k] = a[k][n] / a[k][k];
            for (std::size_t k = 0; k < n; k++)
                derivatives[k] = (y[(k + 1) % n] - y[k]) / h - h * (2 * m[k] + m[(k + 1) % n]) / 6;
            return derivatives;
        }

        //! The bicubic coefficients of each cell of a CMAP grid (Cmap_grid), as OpenMM computes them
        //! (CMAPTorsionForceImpl::calcMapDerivatives): the derivatives of the energy with respect to phi, psi,
        //! and phi and psi, at the knots, from periodic cubic splines along the rows and the columns of the
        //! grid; then, for each cell, the 16 coefficients from the energies and derivatives at its corners
        //! (Numerical Recipes, bcucof).
        static std::vector<std::array<Molar_energy_quantity, 16>> compute_cmap_coefficients(unsigned n, const std::vector<Molar_energy_quantity> &energies) {
            std::vector<FT> e(n * n), d1(n * n), d2(n * n), d12(n * n), y(n);
            for (std::size_t k = 0; k < n * n; k++)
                e[k] = UnitSystemTraits::value(energies[k]);
            for (unsigned j = 0; j < n; j++) {
                // along phi (index i), at psi_j
                for (unsigned i = 0; i < n; i++)
                    y[i] = e[i + n * j];
                std::vector<FT> d = get_periodic_spline_derivatives(y);
                for (unsigned i = 0; i < n; i++)
                    d1[i + n * j] = d[i];
            }
            for (unsigned i = 0; i < n; i++) {
                // along psi (index j), at phi_i
                for (unsigned j = 0; j < n; j++)
                    y[j] = e[i + n * j];
                std::vector<FT> d = get_periodic_spline_derivatives(y);
                for (unsigned j = 0; j < n; j++)
                    d2[i + n * j] = d[j];
            }
            for (unsigned j = 0; j < n; j++) {
                // the derivative along psi, derived along phi
                for (unsigned i = 0; i < n; i++)
                    y[i] = d2[i + n * j];
                std::vector<FT> d = get_periodic_spline_derivatives(y);
                for (unsigned i = 0; i < n; i++)
                    d12[i + n * j] = d[i];
            }

            static const int weights[16][16] = {{1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},       {0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0},
                                                {-3, 0, 0, 3, 0, 0, 0, 0, -2, 0, 0, -1, 0, 0, 0, 0},     {2, 0, 0, -2, 0, 0, 0, 0, 1, 0, 0, 1, 0, 0, 0, 0},
                                                {0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},       {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0},
                                                {0, 0, 0, 0, -3, 0, 0, 3, 0, 0, 0, 0, -2, 0, 0, -1},     {0, 0, 0, 0, 2, 0, 0, -2, 0, 0, 0, 0, 1, 0, 0, 1},
                                                {-3, 3, 0, 0, -2, -1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},     {0, 0, 0, 0, 0, 0, 0, 0, -3, 3, 0, 0, -2, -1, 0, 0},
                                                {9, -9, 9, -9, 6, 3, -3, -6, 6, -6, -3, 3, 4, 2, 1, 2},  {-6, 6, -6, 6, -4, -2, 2, 4, -3, 3, 3, -3, -2, -1, -1, -2},
                                                {2, -2, 0, 0, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},       {0, 0, 0, 0, 0, 0, 0, 0, 2, -2, 0, 0, 1, 1, 0, 0},
                                                {-6, 6, -6, 6, -3, -3, 3, 3, -4, 4, 2, -2, -2, -2, -1, -1}, {4, -4, 4, -4, 2, 2, -2, -2, 2, -2, -2, 2, 1, 1, 1, 1}};
            const FT delta = 2 * CGAL_PI / n;
            std::vector<std::array<Molar_energy_quantity, 16>> coefficients(n * n);
            for (unsigned i = 0; i < n; i++)
                for (unsigned j = 0; j < n; j++) {
                    // the corners (i, j), (i + 1, j), (i + 1, j + 1), (i, j + 1)
                    const unsigned next_i = (i + 1) % n, next_j = (j + 1) % n;
                    const std::array<unsigned, 4> corners = {i + n * j, next_i + n * j, next_i + n * next_j, i + n * next_j};
                    std::array<FT, 16> rhs;
                    for (unsigned k = 0; k < 4; k++) {
                        rhs[k] = e[corners[k]];
                        rhs[k + 4] = d1[corners[k]] * delta;
                        rhs[k + 8] = d2[corners[k]] * delta;
                        rhs[k + 12] = d12[corners[k]] * delta * delta;
                    }
                    for (unsigned k = 0; k < 16; k++) {
                        FT sum = 0;
                        for (unsigned m = 0; m < 16; m++)
                            sum += weights[k][m] * rhs[m];
                        coefficients[i + n * j][k] = sum * UnitSystemTraits::energy_unit / UnitSystemTraits::amount_unit;
                    }
                }
            return coefficients;
        }

        static void parse_force_field_non_bonded_force(rapidxml::xml_node<> *a_node) {
            if (has_key(a_node, "coulombscale"))
                set_fudge_QQ_constant(get_rational_value(a_node, "coulombscale", FT()));
            if (has_key(a_node, "coulomb14scale"))
                set_fudge_QQ14_constant(get_rational_value(a_node, "coulomb14scale", FT()));
            if (has_key(a_node, "ljscale"))
                set_fudge_LJ_constant(get_rational_value(a_node, "ljscale", FT()));
            if (has_key(a_node, "lj14scale"))
                set_fudge_LJ14_constant(get_rational_value(a_node, "lj14scale", FT()));

            for_each_element(a_node, [&](rapidxml::xml_node<> *cur_node, const std::string &node_name) {
                if (node_name == "Atom") {
                    FT sigma = get_rational_value(cur_node, "sigma", FT());
                    FT epsilon = get_rational_value(cur_node, "epsilon", FT());
                    // SBL layout: the charge of the integer type. Recent OpenMM layout: the charges are those
                    // of the residues (UseAttributeFromResidue), unless the Atom gives one.
                    const bool sbl_layout = !has_key(cur_node, "class") && is_integer_type(get_value(cur_node, "type"));
                    for (unsigned index : get_atom_indices(cur_node, "NonbondedForce")) {
                        if (sbl_layout || has_key(cur_node, "charge"))
                            set_electrostatic_charge(index, get_rational_value(cur_node, "charge", FT()));
                        set_Lennard_Jones_epsilon_constant(index, epsilon);
                        set_Lennard_Jones_sigma_constant(index, sigma);
                    }
                } else if (node_name == "Pair") {
                    std::string p1 = s_index_to_type[get_value(cur_node, "type1", int())];
                    if (p1.compare("") == 0)
                        p1 = "*";
                    std::string p2 = s_index_to_type[get_value(cur_node, "type2", int())];
                    if (p2.compare("") == 0)
                        p2 = "*";
                    FT att = get_rational_value(cur_node, "attractive", FT());
                    FT rep = get_rational_value(cur_node, "repulsive", FT());
                    set_Lennard_Jones_attractive_constant(p1, p2, att);
                    set_Lennard_Jones_repulsive_constant(p1, p2, rep);
                }
            });
        }

        //! The integer types of an Atom of a NonbondedForce or LennardJonesForce, as in OpenMM: its type
        //! (attribute type), or all the types of its class (attribute class, ff19SB)
        static std::vector<unsigned> get_atom_indices(rapidxml::xml_node<> *node, const std::string &force) {
            std::vector<unsigned> indices;
            if (has_key(node, "class")) {
                const std::string c = get_value(node, "class");
                for (const auto &[index, index_class] : s_index_to_type)
                    if (index_class == c)
                        indices.push_back(index);
                return indices;
            }
            const std::string type = get_value(node, "type");
            if (is_integer_type(type))
                return {unsigned(atoi(type.c_str()))};
            if (s_named_type_to_class.find(type) == s_named_type_to_class.end())
                throw std::runtime_error("Potential_energy_parameters: unknown atom type " + type + " in " + force);
            return s_named_type_to_indices[type];
        }

        //! The Lennard-Jones parameters of the files of OpenMM for CHARMM, which replace those of the
        //! NonbondedForce: sigma and epsilon of each type, and of its 1-4 pairs (sigma14, epsilon14; sigma
        //! and epsilon if absent), and the NBFIX pairs of types
        static void parse_force_field_Lennard_Jones_force(rapidxml::xml_node<> *a_node) {
            if (has_key(a_node, "lj14scale"))
                set_fudge_LJ14_constant(get_rational_value(a_node, "lj14scale", FT()));
            for_each_element(a_node, [&](rapidxml::xml_node<> *cur_node, const std::string &node_name) {
                if (node_name == "Atom") {
                    const FT sigma = get_rational_value(cur_node, "sigma", FT()), epsilon = get_rational_value(cur_node, "epsilon", FT());
                    const FT sigma14 = has_key(cur_node, "sigma14") ? get_rational_value(cur_node, "sigma14", FT()) : sigma;
                    const FT epsilon14 = has_key(cur_node, "epsilon14") ? get_rational_value(cur_node, "epsilon14", FT()) : epsilon;
                    for (unsigned index : get_atom_indices(cur_node, "LennardJonesForce")) {
                        set_Lennard_Jones_sigma_constant(index, sigma);
                        set_Lennard_Jones_epsilon_constant(index, epsilon);
                        set_Lennard_Jones_sigma14_constant(index, sigma14);
                        set_Lennard_Jones_epsilon14_constant(index, epsilon14);
                    }
                } else if (node_name == "NBFixPair")
                    set_Lennard_Jones_pair_fix(get_class(cur_node, 1), get_class(cur_node, 2), get_rational_value(cur_node, "sigma", FT()), get_rational_value(cur_node, "epsilon", FT()));
            });
        }

        //! @}
        //! \name Accessors
        //! @{

    public:
        // The entries of a bond, an angle, a Urey-Bradley term and a proper dihedral (either order); NULL if none
        static const Harmonic_parameters<Length_quantity, Bond_force_constant_quantity> *get_bond_parameters(const Covalent_structure &C, const Particle_rep &p, const Particle_rep &q) {
            return find_best_parameter<2>(C, {p, q}, s_bond_parameters);
        }
        static const Harmonic_parameters<Angle_quantity, Angle_force_constant_quantity> *get_bond_angle_parameters(const Covalent_structure &C, const Particle_rep &p, const Particle_rep &q, const Particle_rep &r) {
            return find_best_parameter<3>(C, {p, q, r}, s_bond_angle_parameters);
        }
        static const Harmonic_parameters<Length_quantity, Bond_force_constant_quantity> *get_Urey_Bradley_parameters(const Covalent_structure &C, const Particle_rep &p, const Particle_rep &q, const Particle_rep &r) {
            return find_best_parameter<3>(C, {p, q, r}, s_Urey_Bradley_parameters);
        }
        static const Periodic_terms<Molar_energy_quantity> *get_torsion_angle_terms(const Covalent_structure &C, const Particle_rep &p, const Particle_rep &q, const Particle_rep &r, const Particle_rep &t) {
            return find_best_parameter<4>(C, {p, q, r, t}, s_torsion_angle_terms);
        }
        static const Periodic_terms<Molar_energy_quantity> *get_torsion_angle_terms(const Covalent_structure &C, const typename Covalent_structure::Torsion_angle_rep &b) {
            return get_torsion_angle_terms(C, C.get_particle_rep(b, 0), C.get_particle_rep(b, 1), C.get_particle_rep(b, 2), C.get_particle_rep(b, 3));
        }

        // For bond length potential energy calculations
        static Length_quantity get_equilibrium_bond_length(const Covalent_structure &C, const Particle_rep &p, const Particle_rep &q) {
            return value_or_zero(get_bond_parameters(C, p, q), &Harmonic_parameters<Length_quantity, Bond_force_constant_quantity>::value);
        }
        static Length_quantity get_equilibrium_bond_length(const Covalent_structure &C, const typename Covalent_structure::Bond_rep &b) {
            return get_equilibrium_bond_length(C, C.get_particle_rep(b, 0), C.get_particle_rep(b, 1));
        }

        // name rk_r in Wales code
        static Bond_force_constant_quantity get_bond_length_force_constant(const Covalent_structure &C, const Particle_rep &p, const Particle_rep &q) {
            return value_or_zero(get_bond_parameters(C, p, q), &Harmonic_parameters<Length_quantity, Bond_force_constant_quantity>::k);
        }
        static Bond_force_constant_quantity get_bond_length_force_constant(const Covalent_structure &C, const typename Covalent_structure::Bond_rep &b) {
            return get_bond_length_force_constant(C, C.get_particle_rep(b, 0), C.get_particle_rep(b, 1));
        }

        // For bond angle potential energy calculations
        static Angle_quantity get_equilibrium_bond_angle(const Covalent_structure &C, const Particle_rep &p, const Particle_rep &q, const Particle_rep &r) {
            return value_or_zero(get_bond_angle_parameters(C, p, q, r), &Harmonic_parameters<Angle_quantity, Angle_force_constant_quantity>::value);
        }
        static Angle_quantity get_equilibrium_bond_angle(const Covalent_structure &C, const typename Covalent_structure::Bond_angle_rep &b) {
            return get_equilibrium_bond_angle(C, C.get_particle_rep(b, 0), C.get_particle_rep(b, 1), C.get_particle_rep(b, 2));
        }

        // name rk_theta in Wales code
        static Angle_force_constant_quantity get_bond_angle_force_constant(const Covalent_structure &C, const Particle_rep &p, const Particle_rep &q, const Particle_rep &r) {
            return value_or_zero(get_bond_angle_parameters(C, p, q, r), &Harmonic_parameters<Angle_quantity, Angle_force_constant_quantity>::k);
        }
        static Angle_force_constant_quantity get_bond_angle_force_constant(const Covalent_structure &C, const typename Covalent_structure::Bond_angle_rep &b) {
            return get_bond_angle_force_constant(C, C.get_particle_rep(b, 0), C.get_particle_rep(b, 1), C.get_particle_rep(b, 2));
        }

        // For Urey-Bradley potential energy calculations
        static Length_quantity get_equilibrium_Urey_Bradley(const Covalent_structure &C, const Particle_rep &p, const Particle_rep &q, const Particle_rep &r) {
            return value_or_zero(get_Urey_Bradley_parameters(C, p, q, r), &Harmonic_parameters<Length_quantity, Bond_force_constant_quantity>::value);
        }
        static Length_quantity get_equilibrium_Urey_Bradley(const Covalent_structure &C, const typename Covalent_structure::Bond_angle_rep &b) {
            return get_equilibrium_Urey_Bradley(C, C.get_particle_rep(b, 0), C.get_particle_rep(b, 1), C.get_particle_rep(b, 2));
        }

        static Bond_force_constant_quantity get_Urey_Bradley_force_constant(const Covalent_structure &C, const Particle_rep &p, const Particle_rep &q, const Particle_rep &r) {
            return value_or_zero(get_Urey_Bradley_parameters(C, p, q, r), &Harmonic_parameters<Length_quantity, Bond_force_constant_quantity>::k);
        }
        static Bond_force_constant_quantity get_Urey_Bradley_force_constant(const Covalent_structure &C, const typename Covalent_structure::Bond_angle_rep &b) {
            return get_Urey_Bradley_force_constant(C, C.get_particle_rep(b, 0), C.get_particle_rep(b, 1), C.get_particle_rep(b, 2));
        }

        // For torsion angle potential energy calculations
        static unsigned get_torsion_angle_number_of_periods(const Covalent_structure &C, const typename Covalent_structure::Torsion_angle_rep &b) {
            const Periodic_terms<Molar_energy_quantity> *terms = get_torsion_angle_terms(C, b);
            return terms == NULL ? 0 : terms->size();
        }

        //! The i-th term (periodicity, phase, force constant) of the dihedral, by increasing periodicity
        static std::tuple<unsigned, Angle_quantity, Molar_energy_quantity> get_torsion_angle_parameters(const Covalent_structure &C, const typename Covalent_structure::Torsion_angle_rep &b, unsigned i) {
            const Periodic_terms<Molar_energy_quantity> *terms = get_torsion_angle_terms(C, b);
            if (terms == NULL || i >= terms->size()) {
                assert(false);
                return std::tuple<unsigned, Angle_quantity, Molar_energy_quantity>();
            }
            auto it = std::next(terms->begin(), i);
            return std::tuple<unsigned, Angle_quantity, Molar_energy_quantity>{it->first, it->second.phase, it->second.k};
        }

        // Defines the four coefficients for each secondary structure element.
        static Molar_energy_quantity get_dihedral_coefficient(const Covalent_structure &C, const Particle_rep &p, unsigned i) {
            assert(i < 4);
            return s_dihedral_coefficients[s_secondary_structure[p]][i];
        }

        // For vdW potential energy calculations: from the sigmas of the particles if both are positive,
        // else from the constants given per pair of classes
        static LJ_6_quantity get_Lennard_Jones_attractive_constant(const Covalent_structure &C, const Particle_rep &p, const Particle_rep &q) {
            if (s_ignore_1_3_interactions && C.are_1_3(p, q))
                return 0;
            Length_quantity sigma;
            Molar_energy_quantity epsilon;
            if (!get_pair_sigma_epsilon(C, p, q, sigma, epsilon))
                return 0;
            if (UnitSystemTraits::value(sigma) > 0) {
                // The attractive term is set to -4*sigma^6
                auto v2 = sigma * sigma;
                return -4. * v2 * v2 * v2;
            }
            const LJ_6_quantity *constant = find_best_parameter<2>(C, {p, q}, s_Lennard_Jones_attractive_constants);
            if (constant == NULL)
                return 0;
            return *constant;
        }

        static LJ_12_quantity get_Lennard_Jones_repulsive_constant(const Covalent_structure &C, const Particle_rep &p, const Particle_rep &q) {
            if (s_ignore_1_3_interactions && C.are_1_3(p, q))
                return 0;
            Length_quantity sigma;
            Molar_energy_quantity epsilon;
            if (!get_pair_sigma_epsilon(C, p, q, sigma, epsilon))
                return 0;
            if (UnitSystemTraits::value(sigma) > 0) {
                // The repulsive term is set to 4*sigma^12
                auto v2 = sigma * sigma;
                LJ_6_quantity v6 = v2 * v2 * v2;
                LJ_12_quantity v12 = 4. * v6 * v6;
                return v12;
            }
            const LJ_12_quantity *constant = find_best_parameter<2>(C, {p, q}, s_Lennard_Jones_repulsive_constants);
            if (constant == NULL)
                return 0;
            return *constant;
        }

        static Molar_energy_quantity get_Lennard_Jones_epsilon_constant(const Covalent_structure &C, const Particle_rep &p, const Particle_rep &q) {
            if (s_ignore_1_3_interactions && C.are_1_3(p, q))
                return 0;
            Length_quantity sigma;
            Molar_energy_quantity eps;
            if (!get_pair_sigma_epsilon(C, p, q, sigma, eps))
                return 0;
            eps *= C.are_1_4(p, q) ? s_fudge_LJ14_constant : s_fudge_LJ_constant;
            return eps;
        }

        static Charge_quantity get_electrostatic_charge(const Covalent_structure &C, const Particle_rep &p) {
            typename Name_to_index_map::const_iterator it = s_name_to_index.find(get_particle_type(C, p));
            if (it == s_name_to_index.end())
                return 0. * get_input_charge_unit();
            return s_electrostatic_charges[it->second];
        }

        static Dielectric_constant_quantity get_dielectric_constant(const Covalent_structure &C, const Particle_rep &p, const Particle_rep &q) {
            if (s_ignore_1_3_interactions && C.are_1_3(p, q))
                return 0;
            auto eps = 1. * UnitSystemTraits::charge_unit * UnitSystemTraits::charge_unit / UnitSystemTraits::length_unit / UnitSystemTraits::energy_unit * UnitSystemTraits::amount_unit;
            eps /= C.are_1_4(p, q) ? s_fudge_QQ14_constant : s_fudge_QQ_constant;
            return eps;
        }

        //! @}

    private:
        //! Sigma and epsilon of the pair p, q, before the scaling factors: the mean of their sigmas (0 if one
        //! of them has no positive sigma) and the square root of the product of their epsilons (1 if one of
        //! them has none), those of the 1-4 pairs for a 1-4 pair if the force field gives them; or those of
        //! their pair of classes if it is a NBFIX pair. False if the name of one of them has no type (the
        //! find before operator[], which would insert the unknown name with the type 0: bug B7).
        static bool get_pair_sigma_epsilon(const Covalent_structure &C, const Particle_rep &p, const Particle_rep &q, Length_quantity &sigma, Molar_energy_quantity &epsilon) {
            typename Name_to_index_map::const_iterator it_p = s_name_to_index.find(get_particle_type(C, p));
            if (it_p == s_name_to_index.end())
                return false;
            typename Name_to_index_map::const_iterator it_q = s_name_to_index.find(get_particle_type(C, q));
            if (it_q == s_name_to_index.end())
                return false;
            const bool is_1_4 = !s_Lennard_Jones_sigma14_constants.empty() && C.are_1_4(p, q);
            const Unary_length_nonbonded_map &sigmas = is_1_4 ? s_Lennard_Jones_sigma14_constants : s_Lennard_Jones_sigma_constants;
            const Unary_energy_nonbonded_map &epsilons = is_1_4 ? s_Lennard_Jones_epsilon14_constants : s_Lennard_Jones_epsilon_constants;
            typename Unary_length_nonbonded_map::const_iterator sigma_p = sigmas.find(it_p->second);
            typename Unary_length_nonbonded_map::const_iterator sigma_q = sigmas.find(it_q->second);
            sigma = 0. * UnitSystemTraits::angstroms;
            if (sigma_p != sigmas.end() && UnitSystemTraits::value(sigma_p->second) > 0 && sigma_q != sigmas.end() && UnitSystemTraits::value(sigma_q->second) > 0)
                sigma = 0.5 * (sigma_p->second + sigma_q->second);
            typename Unary_energy_nonbonded_map::const_iterator eps_p = epsilons.find(it_p->second);
            typename Unary_energy_nonbonded_map::const_iterator eps_q = epsilons.find(it_q->second);
            epsilon = 1. * get_input_molar_energy_unit();
            if (eps_p != epsilons.end() && eps_q != epsilons.end())
                epsilon = CGAL::sqrt(UnitSystemTraits::value(eps_p->second) * UnitSystemTraits::value(eps_q->second)) * UnitSystemTraits::energy_unit / UnitSystemTraits::amount_unit;
            const std::pair<Length_quantity, Molar_energy_quantity> *fix = get_Lennard_Jones_pair_fix(s_index_to_type[it_p->second], s_index_to_type[it_q->second]);
            if (fix != NULL) {
                sigma = fix->first;
                epsilon = fix->second;
            }
            return true;
        }

    public:
        //! Sigma and epsilon of the NBFIX pair of classes, NULL if none
        static const std::pair<Length_quantity, Molar_energy_quantity> *get_Lennard_Jones_pair_fix(const std::string &c1, const std::string &c2) {
            typename Tuple_map<2, std::pair<Length_quantity, Molar_energy_quantity>>::const_iterator it = s_Lennard_Jones_pair_fixes.find({std::min(c1, c2), std::max(c1, c2)});
            return it == s_Lennard_Jones_pair_fixes.end() ? NULL : &it->second;
        }

    }; // end class T_Potential_energy_parameters_loader

} // end namespace SBL::IO

#endif // _SBL_IO_POTENTIAL_ENERGY_PARAMETERS_LOADER_HPP_
