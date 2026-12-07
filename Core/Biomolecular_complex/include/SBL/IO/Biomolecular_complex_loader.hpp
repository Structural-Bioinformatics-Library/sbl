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

/** \file Biomolecular_complex_loader.hpp
    \brief Loader of biomolecular complexes (proteins and nucleic acids) from PDB and mmCIF files.
    \author Nelson Feyeux
    \details
    <b>Namespace</b>: SBL::IO\n
*/

#include <functional>
#include <iostream>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <SBL/CSB/Biomolecular_complex.hpp>
#include <SBL/IO/Molecular_covalent_structure_loader.hpp>

namespace SBL::IO
{
    //! The force field parameters of the loader: nothing without force field
    template <class ForceField>
    struct T_Biomolecular_complex_loader_parameters
    {
        typename ForceField::Potential_energy_parameters_loader m_parameters_loader;
    };

    template <>
    struct T_Biomolecular_complex_loader_parameters<void>
    {
    };

    /**
     \sbl_add_package_main_class{Biomolecular_complex,T_Biomolecular_complex_loader,
     Loader of biomolecular complexes (proteins and nucleic acids) from PDB and mmCIF files,
     \tparam BiomolecularComplex A model of SBL::CSB::T_Biomolecular_complex
     \tparam MCSLoader Loader of the covalent structures.
     }

     \details One complex of all the loaded files (default, e.g. a receptor and a ligand for docking), or one complex
     per loaded file (option --complex-per-file). If the complex has a force field, the loader also reads its parameters
     (option --ff-parameters-filename) and builds the parameterized covalent structures of each complex.
  */
    template <class BiomolecularComplex, class MCSLoader>
    class T_Biomolecular_complex_loader : public Loader_base, private T_Biomolecular_complex_loader_parameters<typename BiomolecularComplex::Force_field>
    {
    public:
        typedef BiomolecularComplex Biomolecular_complex;
        typedef typename Biomolecular_complex::Force_field Force_field;
        typedef MCSLoader Molecular_covalent_structure_loader;

        /*!
         * \copydoc SBL::Modules::T_Module_option_description::add_options
         * @brief Adds the options of the covalent structure loader, --complex-per-file, and those of the force field
         * parameters if any.
         */
        boost::program_options::options_description add_options(void) override;
        /*!
         * \copydoc SBL::Modules::T_Module_option_description::check_options
         */
        bool check_options(std::string &message) const override;
        /*!
         * \copydoc SBL::IO::Loader_base::load
         * @brief Loads the covalent structures, then builds the complexes, and their parameterized covalent
         * structures if they have a force field. Replaces the complexes of a previous call.
         */
        bool load(unsigned verbose, std::ostream &out) override;
        /*!
         * \copydoc SBL::IO::Loader_base::get_name
         */
        std::string get_name(void) const override { return "SBL::IO::T_Biomolecular_complex_loader"; }

        //! One complex per loaded file (true), or one complex of all the loaded files (false, default)
        void set_complex_per_file(bool complex_per_file) { m_complex_per_file = complex_per_file; }

        //! The molecules of the complex given by groups of chains, e.g. {"AB", "C"} (one file only): see
        //! SBL::CSB::T_Biomolecular_complex. Empty (default): the molecules of the covalent bonds.
        void set_molecules(const std::vector<std::string> &molecules) { m_molecules = molecules; }

        //! The complexes: one complex of all the loaded files (or one per file with --complex-per-file).
        //! A complex owns its data (it shares the molecular systems of the files with the loader): it may be moved out of
        //! the loader, e.g. Complex complex = std::move(loader.get_biomolecular_complexes()[0]);, and outlive it.
        const std::vector<Biomolecular_complex> &get_biomolecular_complexes(void) const { return m_complexes; }
        std::vector<Biomolecular_complex> &get_biomolecular_complexes(void) { return m_complexes; }

        //! The loader of the covalent structures
        Molecular_covalent_structure_loader &get_molecular_covalent_structure_loader(void) { return m_molecular_covalent_structure_loader; }

        //! The loader of the force field parameters (with a force field)
        template <class FF = Force_field>
            requires(!std::is_void_v<FF>)
        auto &get_parameters_loader(void)
        {
            return this->m_parameters_loader;
        }

    private:
        void statistics(std::ostream &out) const;

        Molecular_covalent_structure_loader m_molecular_covalent_structure_loader;
        bool m_complex_per_file = false;
        std::vector<std::string> m_molecules;
        std::vector<std::string> m_molecules_option;
        std::vector<Biomolecular_complex> m_complexes;
    }; // class T_Biomolecular_complex_loader

    // Implementation
    //===============================================================================

    template <class BiomolecularComplex, class MCSLoader>
    boost::program_options::options_description
    T_Biomolecular_complex_loader<BiomolecularComplex, MCSLoader>::add_options(){
        boost::program_options::options_description options = m_molecular_covalent_structure_loader.add_options();
        boost::program_options::options_description complex_options("Biomolecular complex loader");
        complex_options.add_options()("complex-per-file", boost::program_options::bool_switch(&m_complex_per_file)->default_value(false), 
                                "One complex per loaded file, instead of one complex of all the loaded files")
            ("molecules", boost::program_options::value<std::vector<std::string>>(&m_molecules_option)->multitoken(), 
                                "The molecules, as groups of chains separated by commas or spaces, e.g. AB,C or AB C: the chains of a group form one molecule, even without covalent bond between them (one file only)");
        options.add(complex_options);
        if constexpr (Biomolecular_complex::has_force_field)
            options.add(this->m_parameters_loader.add_options());
        return options;
    }

    template <class BiomolecularComplex, class MCSLoader>
    bool
    T_Biomolecular_complex_loader<BiomolecularComplex, MCSLoader>::check_options(std::string &message) const {
        if constexpr (Biomolecular_complex::has_force_field)
            return this->m_parameters_loader.check_options(message);
        return true;
    }

    template <class BiomolecularComplex, class MCSLoader>
    bool T_Biomolecular_complex_loader<BiomolecularComplex, MCSLoader>::load(unsigned verbose, std::ostream &out) {
        typedef typename Biomolecular_complex::Molecular_system Molecular_system;
        typedef typename Biomolecular_complex::Molecular_covalent_structure Molecular_covalent_structure;

        m_complexes.clear();
        std::string message;
        if (!this->check_options(message))
        {
            std::cerr << message << std::endl;
            return false;
        }

        // The force field: loaded before the covalent structures, whose parameters are built from it
        if constexpr (Biomolecular_complex::has_force_field)
        {
            Force_field::set_parameters(this->m_parameters_loader);
            if (!this->m_parameters_loader.load(verbose, out))
                return false;
        }

        // Step 1: the covalent structure of each file
        if (!m_molecular_covalent_structure_loader.load(verbose, out))
            return false;

        // Step 2: the molecular system and the covalent structure of each file. A file whose molecular system or
        // covalent structure is not valid has neither, so that the valid covalent structures follow the valid
        // molecular systems.
        const std::vector<std::string> &paths = m_molecular_covalent_structure_loader.get_loaded_file_paths();
        const std::vector<bool> &mcsl_files_valid = m_molecular_covalent_structure_loader.are_files_valid();
        const std::vector<bool> &msl_files_valid = m_molecular_covalent_structure_loader.T_Unified_molecular_system_loader<Molecular_system>::are_files_valid();
        if (mcsl_files_valid.size() != msl_files_valid.size())
        {
            std::cerr << "T_Biomolecular_complex_loader: " << msl_files_valid.size() << " molecular systems for " << mcsl_files_valid.size() << " covalent structures" << std::endl;
            return false;
        }
        std::vector<std::string> names;
        std::vector<std::shared_ptr<Molecular_system>> molecular_systems;
        std::vector<std::reference_wrapper<const Molecular_covalent_structure>> file_structures;
        int ms_i = -1, mcs_i = -1;
        for (std::size_t i = 0; i < msl_files_valid.size(); ++i)
        {
            if (!msl_files_valid[i])
                continue;
            ++ms_i;
            if (!mcsl_files_valid[i])
                continue;
            ++mcs_i;
            names.push_back(i < paths.size() ? paths[i] : std::to_string(i));
            molecular_systems.push_back(m_molecular_covalent_structure_loader.get_molecular_systems()[ms_i]);
            file_structures.push_back(std::cref(m_molecular_covalent_structure_loader.get_molecular_covalent_structures()[mcs_i]));
        }

        // The groups of chains of --molecules, if any: one file only
        if (!m_molecules_option.empty())
        {
            m_molecules.clear();
            for (const std::string &token : m_molecules_option) {
                std::stringstream groups(token);
                for (std::string group; std::getline(groups, group, ',');)
                    if (!group.empty())
                        m_molecules.push_back(group);
            }
        }
        if (!m_molecules.empty() && names.size() != 1)
        {
            std::cerr << "T_Biomolecular_complex_loader: --molecules needs one file, not " << names.size() << std::endl;
            return false;
        }

        // Step 3: the complexes. A complex whose files are not consistent (atom missing from a model, numbers of
        // models) is not built.
        try
        {
            if (!m_molecules.empty())
                m_complexes.emplace_back(names[0], molecular_systems[0], file_structures[0], m_molecules);
            else if (!m_complex_per_file)
            {
                if (!names.empty())
                {
                    std::string name = names[0];
                    for (std::size_t i = 1; i < names.size(); ++i)
                        name += " + " + names[i];
                    m_complexes.emplace_back(name, molecular_systems, file_structures);
                }
            }
            else
                for (std::size_t i = 0; i < names.size(); ++i)
                    m_complexes.emplace_back(names[i], molecular_systems[i], file_structures[i]);
        }
        catch (const std::runtime_error &e)
        {
            std::cerr << "T_Biomolecular_complex_loader: " << e.what() << std::endl;
            m_complexes.clear();
            return false;
        }
        if constexpr (Biomolecular_complex::has_force_field)
            for (Biomolecular_complex &complex : m_complexes)
                complex.build_covalent_structures_FF_parameterized(this->m_parameters_loader);

        if (verbose)
        {
            out << "Biomolecular complex loader statistics: " << std::endl;
            this->statistics(out);
        }
        return true;
    }

    template <class BiomolecularComplex, class MCSLoader>
    void T_Biomolecular_complex_loader<BiomolecularComplex, MCSLoader>::statistics(std::ostream &out) const {
        out << "Number of loaded complexes: " << m_complexes.size() << std::endl;
        for (const Biomolecular_complex &complex : m_complexes)
        {
            out << "-- complex " << complex.get_name() << ": " << complex.get_molecules().size() << " molecule(s)" << std::endl;
            for (const auto &molecule : complex.get_molecules())
            {
                out << "---- molecule of ";
                if (complex.get_molecular_systems().size() > 1)
                    out << "file " << molecule.get_file() << ", ";
                out << "chain(s) ";
                for (char c : molecule.get_chains())
                    out << c;
                out << ": " << molecule.get_covalent_structure().get_number_of_embedded_particles() << " embedded particles, "
                    << molecule.get_proteins().size() << " protein(s), " << molecule.get_nucleic_acids().size() << " nucleic acid(s)" << std::endl;
            }
        }
    }
} // namespace SBL::IO
