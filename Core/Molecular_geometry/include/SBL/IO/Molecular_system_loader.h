#pragma once

#include <iostream>

/** \file Molecular_system_loader.hpp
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

namespace SBL {
    namespace IO {
        //TODO: should occupancy policy be CSB or IO namespace ?
        //! Enumeration of the different policies for the occupancy of an atom.
        //
        enum Occ_pol
        {
            OP_ALL = 1, //  all kind of occupancy is accepted
            OP_FORBIDDEN = 2,// there is no occupancy, no used
            OP_NONE = 3, // accept only if there is no occupancy.
            OP_MAX = 4, // accept only atoms with their maximal occupancy
            OP_MIN = 5, // accept only atoms with their minimal occupancy
            OP_LIST = 6 // not used
        };

        // TODO: The class should expose the molecular systems
        // TODO: remove template from class and provide it only for build(_systems) and get(_system)
        // TODO : All Molecular_system must inherit from the same type not necessrily
        // TODO: verbose should be a general flag to the class with different level ? SBL::verbosity ? -> m_verbose 0 -> 3 exists dans Module_based_workflow
        template<typename Molecular_system = Molecular_system<Default_system_items, EPIC_kernel_with_atom::Point_3>>
        class Molecular_system_loader  : public IO::Loader_base{

        public:
            Molecular_system_loader(void);

            void set_file_paths(const std::list<std::filesystem::path>&);
            void set_file_names(const std::vector<std::string>&);
            void set_loaded_chains(const std::vector<std::string>&);
            void set_load_water(bool);
            void set_load_hetatms(bool);
            void set_load_hydrogens(bool);
            void set_water_B_factor_limit(double);
            void set_occupancy_mode(unsigned);

            bool load(unsigned verbose, std::ostream& out) override;
            void clear(void);

            void build(void);

            // TODO: it would be sweet that only the build method was templated
            // TODO: and that the systems would not be part of the class
            // TODO: could also use a back inserter
            template <typename MolecularSystem>
            void build(std::vector<MolecularSystem>& systems)
            {
                for (auto& s : this->molecular_systems) {
                    // TODO: a copy happens here
                    systems.push_back(*s);
                }
                return;
            }

            virtual boost::program_options::options_description add_options(void) const override;

            // TODO: Should this not be implemented at the Molecular_system level ?
            void check_validity(void);
            void statistics(std::ostream& out);

            inline const std::vector<Molecular_system*> get_molecular_systems(void) const;

            // TODO: geometric models ??? nothing much to do with geometric models, it either refers to files or molecular systems : to correct
            unsigned get_number_of_loaded_geometric_models(void) const;
            // TODO: allow for loading a single model, 0 if unset -> load everything
            inline unsigned get_model_number(void) const;

            // TODO: geometric model refers here to models .... geometric is not only useless but meaningless, it depengs on the Molecular_system provided by the user...
            inline const typename Molecular_system::Model& get_geometric_model(void) const;
            inline const typename Molecular_system::Model& get_geometric_model(unsigned i, unsigned n) const;


        protected:
            // TODO: why prefixing members : s , m_
            // TODO: remove the following
            //! File listing PDB file names.:
            static std::string                                 s_file_name_list;
            //! List of PDB file names.
            static std::vector<std::string>                    s_file_names;
            // TODO : Replace by
            // std::list<std::filesystem::path> file_paths;

            std::vector<Molecular_system*>                         molecular_systems;

            // TODO: should this be here ?
            std::vector<bool>                                       m_file_exists;
            //! Number of actually discarded atoms for each loaded PDB file (not the sum of all discarded atoms in each category).
            std::vector<std::size_t>                                m_atm_discarded;
            // TODO: if no water and no htm, should we count removed water as removed htm ? yes
            // TODO: problem, if we remove h because HOH, we wont remove it as hydrogen
            // TODO: all to be discarded have to be counted first
            //! Number of discarded atom for not beeing in loaded chains.
            std::vector<std::size_t>                                m_chain_discarded;
            //! Number of discarded atom for having a too great B factor for each loaded PDB file.
            std::vector<std::size_t>                                m_temp_discarded;
            //! Number of discarded hetero-atoms for each loaded PDB file.
            std::vector<std::size_t>                                m_htm_discarded;
            //! Number of discarded water atoms for each loaded PDB file.
            std::vector<std::size_t>                                m_hoh_discarded;
            //! Number of discarded hydrogens for each loaded PDB file.
            std::vector<std::size_t>                                m_h_discarded;
            //! Number of discarded alternate location atoms for each loaded PDB file.
            std::vector<std::size_t>                                m_alt_discarded;

            std::vector<std::set<char> >                    m_altlocs;
            std::vector<std::vector<std::string> >          m_atoms_not_full_occupancy;
            std::vector<int>                                m_atoms_null_occupancy;
            std::vector<char>                               m_selected_altlocs;

            // PARAMETERS
            //
            // TODO: why static ? boost_program option to decouple
            //
            //! Tag checking that water molecules are loaded.
            static bool                                        s_load_water;
            //! Tag checking that atoms not specified for any system are loaded in a supplemental system.
            static bool                                        s_load_hetatms;
            //! Tag checking that hydrogen is loaded.
            static bool                                        s_load_hydrogens;
            //TODO: handle alternate : fc lokks at it
            //! Specification of an alternate selection.
            static char                                        s_alternate_selected;
            //TODO: handle alternates_alternate_selected;
            //! Occupancy policy mode.
            static unsigned                                    s_occupancy_mode;
            //! Temperature threshold for loading the atoms.
            static double                                      s_water_B_factor_limit;
            //! Tag for checking if the PDB is coherent.
            static unsigned                                    s_pdb_checker;
            //! List of chains to be loaded (if empty, all of them are loaded).
            static std::vector<std::string>                    s_loaded_chains;

            //! When several models are in a PDB file, select one of them.
            static unsigned s_model_number;
        };
    }
}

#include "Molecular_system_loader.hpp"
