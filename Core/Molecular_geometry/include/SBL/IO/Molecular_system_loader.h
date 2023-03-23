#pragma once

#include <iostream>

#include <SBL/IO/Occupancy_policy.h>

/** \file Molecular_system_loader.h
    \brief Loader for molecular systems from MMCIF / PDB files wrapping libcifpp library
    \author Côme Le Breton
    \details
    <b>Namespace</b>: IO\n
    <b>Dependency level</b>: 0\n
    <b>Dependency list</b>: None\n
    <b>External Dependency list</b> : None\n
*/

//TODO : understand the real (no) need for this...
#include <SBL/CSB/CGAL/EPIC_kernel_with_atom.h>

#include <SBL/IO/Loader_base.hpp>

#include <SBL/CSB/Molecular_system.h>
#include <SBL/CSB/Default_system_items.hpp>

#include <SBL/CSB/macros.h>

namespace SBL {
    namespace IO {
        // TODO: remove template from class and provide it only for build(_systems) and get(_system)
        // TODO: verbose should be a general flag to the class with different level ?
        // SBL::verbosity ? -> m_verbose 0 -> 3 exists dans Module_based_workflow
        template<typename Molecular_system = Molecular_system<Default_system_items, EPIC_kernel_with_atom::Point_3>>
        class T_Molecular_system_loader : public Loader_base
        {
        public:
            typedef T_Molecular_system_loader<Molecular_system> Self;

        public:
            T_Molecular_system_loader(void);
            ~T_Molecular_system_loader(void);

            // TODO: boost_program option to decouple to avoid static members
            DECLARE_SET_AND_GET_STATIC(loaded_file_paths, std::vector<std::string>);
            DECLARE_SET_AND_GET_STATIC(loaded_chains, std::vector<std::string>);
            // TODO: filter base of model number
            DECLARE_SET_AND_GET_STATIC(loaded_models, std::vector<std::size_t>);
            DECLARE_SET_AND_GET_STATIC(loaded_water, bool);
            DECLARE_SET_AND_GET_STATIC(loaded_hetatms, bool);
            DECLARE_SET_AND_GET_STATIC(loaded_hydrogens, bool);
            DECLARE_SET_AND_GET_STATIC(loaded_alternate_selected, char);
            DECLARE_SET_AND_GET_STATIC(loaded_b_factor_limit, double);
            DECLARE_SET_AND_GET_STATIC(loaded_occupancy_mode, unsigned);

            DECLARE_SET_AND_GET_STATIC(pdb_checker, unsigned);

            bool load(unsigned verbose, std::ostream& out) override;

            inline const std::vector<Molecular_system*>& get_molecular_systems(void) const;

            // TODO: Should this not be implemented at the Molecular_system level ?
            void check_validity(void) const;
            void statistics(std::ostream& out) const;

        protected:
            // TODO: the build method really should return Molecular_systems with a move,
            // there is no reason for the T_Molecular_system_loader to take responsability
            // for the storage of the molecular systems
            void build(void);
            virtual boost::program_options::options_description add_options(void) const override;

        protected:
            std::vector<Molecular_system*> m_molecular_systems;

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
