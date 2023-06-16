#pragma once

/** \file Molecular_system_loader.h
    \brief Loader for molecular systems from MMCIF / PDB files wrapping libcifpp library
    \details
    <b>Namespace</b>: IO\n
    <b>Dependency level</b>: 0\n
    <b>Dependency list</b>: None\n
    <b>External Dependency list</b> : None\n
*/

//TODO : understand the real (no) need for this...
#include <SBL/CSB/CGAL/EPIC_kernel_with_atom.h>

#include <SBL/IO/Loader_base.hpp>
#include <SBL/IO/Occupancy_policy.h>

#include <SBL/CSB/Molecular_system.h>
#include <SBL/CSB/Default_system_items.hpp>

#include <SBL/CSB/macros.h>

namespace SBL {
    namespace IO {
        // TODO: verbose should be a general flag to the class with different level ?
        // SBL::verbosity ? -> m_verbose 0 -> 3 exists dans Module_based_workflow

        /*!
         * @brief Class for loading molecular systems.
         *
         * This class provides functionality for loading molecular systems using various options.
         * These options act as filters on the atoms / heteroatoms to load.
         *
         * @tparam Molecular_system_ The type of molecular system to load.
         */
        typedef CSB::Molecular_system<CSB::Default_system_items, CSB::EPIC_kernel_with_atom::Point_3> Default_molecular_system;
        template<typename Molecular_system_ = Default_molecular_system>
        class T_Molecular_system_loader : public Loader_base
        {
        public:
            typedef Molecular_system_ Molecular_system;
            typedef T_Molecular_system_loader<Molecular_system> Self;

        public:
            /*!
             * @brief Default constructor.
             */
            T_Molecular_system_loader(void);

            /*!
             * @brief Destructor.
             */
            virtual ~T_Molecular_system_loader(void);

        public:
            /*!
             * \copydoc SBL::Modules::T_Module_option_description::add_options
             * @brief Adds options specific to the "PDB loader" to the option parser and also as command line arguments.
             */
            virtual boost::program_options::options_description add_options(void) override;
            /*!
             * \copydoc SBL::Modules::T_Module_option_description::check_options
             */
            virtual bool check_options(std::string& message) const override;
            /*!
             * \copydoc SBL::Modules::T_Module_option_description::get_output_prefix
             */
            std::string get_output_prefix(void) const override;
            /*!
             * \copydoc SBL::IO::Loader_base::load
             * @brief Loads the molecular systems.
             * This function loads the molecular systems based on the specified options.
             */
            bool load(unsigned verbose, std::ostream& out) override;
            /*!
             * \copydoc SBL::IO::Loader_base::get_name
             */
            std::string get_name(void) const override;
            /*!
             * @brief Retrieves the molecular systems loaded from the PDB file(s).
             * This function returns a constant reference to the vector containing the molecular systems loaded from the PDB file(s).
             * @return A constant reference to the vector of molecular systems.
             */
            inline const std::vector<Molecular_system*>& get_molecular_systems(void) const;
            /*!
             * @brief Prints statistics about the loaded PDB files.
             * This function prints statistics about the loaded PDB files, including the number of files, their details, and various counts related to the loaded molecular systems.
             * @param out The output stream to which the statistics will be printed.
             */
            void statistics(std::ostream& out) const;
            /*!
             * @brief Performs validity / sanity checks on the loaded PDB file.
             * It notably controls that each residue as a Calpha, and identify missing residues in the sequence.
             * As it returns void, it is only interesting as an informational purpose.
             */
            void check_validity(void) const;

        public:
            SET_AND_GET(loaded_file_paths, std::vector<std::string>);
            SET_AND_GET(loaded_chains, std::vector<std::vector<std::string>>);
            // TODO: filter base of model number
            // TODO: handle wrong model id
            SET_AND_GET(loaded_models, std::vector<std::size_t>);
            SET_AND_GET(loaded_water, bool);
            SET_AND_GET(loaded_hetatms, bool);
            SET_AND_GET(loaded_hydrogens, bool);
            SET_AND_GET(loaded_alternate_selected, char);
            SET_AND_GET(loaded_b_factor_limit, double);
            SET_AND_GET(loaded_occupancy_mode, unsigned);
            SET_AND_GET(pdb_checker, unsigned);

        protected:
            // TODO: the build method really should return Molecular_systems with a move,
            // there is no reason for the T_Molecular_system_loader to take responsability
            // for the storage of the molecular systems
            /*!
             * @brief Loads the molecular systems from the specified files taking into account all the provided options.
             */
            void load_molecular_systems(void);

        protected:
            std::vector<Molecular_system*> m_molecular_systems;

        protected:
            // Option variables
            std::vector<std::string> m_loaded_file_paths = {};
            std::vector<std::vector<std::string>> m_loaded_chains = {};
            std::vector<std::size_t> m_loaded_models = {1};
            bool m_loaded_water = false;
            bool m_loaded_hetatms = false;
            bool m_loaded_hydrogens = false;
            char m_loaded_alternate_selected = ' ';
            unsigned m_loaded_occupancy_mode = 2;
            double m_loaded_b_factor_limit = 80;
            unsigned m_pdb_checker = 0;

            // Verbose variables
            std::vector<bool>        m_file_exist;
            //! Number of actually discarded atoms for each loaded PDB file (not the sum of all discarded atoms in each category).
            std::vector<std::size_t> m_atm_discarded;
            // TODO: if no water and no htm, should we count removed water as removed htm ? yes
            // TODO: problem, if we remove h because HOH, we wont remove it as hydrogen
            // TODO: all to be discarded have to be counted first
            //! Number of discarded atom for not beeing in loaded chains.
            std::vector<std::size_t> m_chain_discarded;
            //! Number of discarded atom for having a too great B factor for each loaded PDB file.
            std::vector<std::size_t> m_temp_discarded;
            //! Number of discarded hetero-atoms for each loaded PDB file.
            std::vector<std::size_t> m_htm_discarded;
            //! Number of discarded water atoms for each loaded PDB file.
            std::vector<std::size_t> m_hoh_discarded;
            //! Number of discarded hydrogens for each loaded PDB file.
            std::vector<std::size_t> m_h_discarded;
            //! Number of discarded alternate location atoms for each loaded PDB file.
            std::vector<std::size_t> m_alt_discarded;

            std::vector<std::set<char>>           m_altlocs;
            std::vector<std::vector<std::string>> m_atoms_not_full_occupancy;
            std::vector<int>                      m_atoms_null_occupancy;
            std::vector<char>                     m_selected_altlocs;
        };
    } // namespace IO
} // namespace SBL

#include "Molecular_system_loader.hpp"
