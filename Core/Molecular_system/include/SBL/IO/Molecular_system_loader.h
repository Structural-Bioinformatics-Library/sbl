#pragma once

/** \file Molecular_system_loader.h
    \brief Loader for molecular systems from MMCIF / PDB files wrapping libcifpp library
    \details
    <b>Namespace</b>: IO\n
    <b>Dependency level</b>: 0\n
    <b>Dependency list</b>: None\n
    <b>External Dependency list</b> : None\n
*/

#include <cif++.hpp>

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
             * @param verbose Verbosity level.
             * @param[out] out Output stream.
             * @return True if loading is successful, false otherwise.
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
            void add_cif_atom_to_sbl_residue(const cif::mm::atom& cif_atom, typename Molecular_system::Residue& sbl_residue, bool is_hetatm);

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

        /*!
         * @brief Adds a CIF atom or hetatom to a SBL residue.
         *
         * This function adds a CIF atom or hetatom to a SBL residue.
         *
         * @param cif_atom The CIF atom to be added.
         * @param sbl_residue The SBL residue to which the CIF atom / hetatom will be added.
         * @param is_hetatm flag indicating whether the atom is a heteroatom.
         */
        template <typename Molecular_system_>
        void T_Molecular_system_loader<Molecular_system_>::add_cif_atom_to_sbl_residue(const cif::mm::atom& cif_atom, typename Molecular_system_::Residue& sbl_residue, bool is_hetatm)
        {
            // db[atom_id].get<std::string, std::string, std::string, char, double, double, double, double, int>("group_PDB", "id", "label_atom_id", "label_alt_id", "Cartn_x", "Cartn_y", "Cartn_z", "occupancy", "B_iso_or_equiv ", "pdbx_formal_charge");
            // Atom can be constructed with double type
            // TODO: Should a converter to FT type be used here ?
            // get_property returns a default value if the key is absent
            // TODO: Should key be checked first -> yes
            // TODO: What should be done if an application requires a specific set of attributes and some are missing ? LineFormat was handy to handle this.
            double x = cif_atom.get_property_float("Cartn_x");
            double y = cif_atom.get_property_float("Cartn_y");
            double z = cif_atom.get_property_float("Cartn_z");
            std::string id = cif_atom.get_property("id");

            double occ = cif_atom.get_property_float("occupancy");
            std::string a_id = cif_atom.get_property("label_atom_id");
            std::string a_alt_id = cif_atom.get_property("label_alt_id");
            std::string temp = cif_atom.get_property("B_iso_or_equiv");
            int charge = cif_atom.get_property_int("pdbx_formal_charge");
            std::string symbol = cif_atom.get_property("type_symbol");

            // TODO : attempt to introduce a concept on members x, y, z (and associated constructor)
            typename Molecular_system_::Atom atom(x, y, z, &sbl_residue);
            atom.is_hetatm() = is_hetatm;
            atom.atom_serial_number() = std::stoi(id);
            atom.atom_name() = a_id;
            atom.alternate_location() = a_alt_id[0];
            atom.occupancy() = occ;
            atom.temperature_factor() = std::stod(temp);
            atom.element() = symbol;
            atom.charge() = charge;

            sbl_residue.add_atom(std::stoi(id), atom);

            return;
        }


        // \relates T_Molecular_system_loader< Molecular_system_ >::T_Molecular_system_loader(void)
        template<typename Molecular_system_>
        T_Molecular_system_loader<Molecular_system_>::T_Molecular_system_loader()
        {};

        template<typename Molecular_system_>
        T_Molecular_system_loader<Molecular_system_>::~T_Molecular_system_loader() {
            for(unsigned i = 0; i < m_molecular_systems.size(); i++) {
                delete m_molecular_systems[i];
            }
            m_molecular_systems.clear();
        };

        template <class Molecular_system_>
        boost::program_options::options_description
        T_Molecular_system_loader<Molecular_system_>::add_options(void) {
            boost::program_options::options_description options("PDB loader");
            options.add_options()
                    ("filename,f",
                            boost::program_options::value<std::vector<std::string> >(&m_loaded_file_paths),
                            "PDB file path.")
                    ("water",                            boost::program_options::bool_switch(&this->m_loaded_water)->implicit_value(true)->default_value(true),
                            "Load water molecules (default is true).")
                    ("hetatoms",                            boost::program_options::bool_switch(&this->m_loaded_hetatms)->implicit_value(true)->default_value(false),
                            "Load hetero-atoms (default is false).")
                    ("hydrogens",                            boost::program_options::bool_switch(&this->m_loaded_hydrogens)->implicit_value(true)->default_value(false),
                            "Load hydrogens (default is false).")
                    ("alternate,a",                            boost::program_options::value<char>(&this->m_loaded_alternate_selected)->default_value(' '),
                            "Alternate coordinates: alternative to be used (default is : first found is used).")
                    ("occupancy-policy,p",                         boost::program_options::value<unsigned>(&this->m_loaded_occupancy_mode)->default_value(2),
                            "Selection policy for atoms with no alternate location and occupancy not equal to 1.\nAllowed values are:\n -p 1 (all) \n -p 2 (forbbiden, default)\n -p 3 (none)\n -p 4 (max)\n -p 5 (min)\n")
                    ("B-factor-limit,B",                            boost::program_options::value<double>(&this->m_loaded_b_factor_limit)->default_value(80, "80"),
                            "Threshold for temperature factors (default max value is 80).")
                    ("load-chains",
                            boost::program_options::value<std::vector<std::vector<std::string>> >(&this->m_loaded_chains),
                            "Subsets of chains to be loaded, one subset for each file.")
                    ("load-models",
                            boost::program_options::value<std::vector<std::size_t> >(&this->m_loaded_models),
                            "Subset of models to be loaded.")
                    ("pdb-checker",                            boost::program_options::value<unsigned>(&this->m_pdb_checker)->default_value(0),
                            "Checks if the PDB is coherent. Allowed values are:\n 0 (no check, default) \n 1 (warning)\n 2 (error)");

            return options;
        }

        template <class Molecular_system_>
        bool
        T_Molecular_system_loader<Molecular_system_>::
        check_options(std::string& message) const {
            //TODO : to finish, but also to improve...
            std::ostringstream oss;
            oss << "Error: ";
            if(m_loaded_file_paths.empty()) {
                oss << " You have to provide a input file name.";
                message = oss.str();
                return false;
            }

            if(m_loaded_occupancy_mode > 5) {
                oss << " You have to specify a valid occupancy mode.";
                message = oss.str();
                return false;
            }

            // Ensure that the chains to load are provided for all files
            if(!m_loaded_chains.empty()) {
                if(m_loaded_chains.size() != m_loaded_file_paths.size()) {
                    oss << " If chains are provided, the number of sets of chains must match the number of files.";
                    message = oss.str();
                    return false;
                }
            }
            return true;
        }

        template <class Molecular_system_>
        bool
        T_Molecular_system_loader<Molecular_system_>::
        load (unsigned verbose, std::ostream& out) {
            std::string message;
            if(!this->check_options(message)) {
                std::cerr << message << std::endl;
                return false;
            }

            this->load_molecular_systems();

            if(m_pdb_checker > 0) {
                if(verbose) {
                    out << "Checking PDB file..." << std::endl;
                }
                this->check_validity();
            }

            if(verbose) {
                this->statistics(out);
            }

            return true;
        }

        template <class Molecular_system_>
        void
        T_Molecular_system_loader<Molecular_system_>::load_molecular_systems(void) {
            // TODO: SBL assumes ids are integers while the mmcif specs suggest chars are allowed : to verify
            std::size_t nb_fp = m_loaded_file_paths.size();
            this->m_file_exist = std::vector<bool>(nb_fp, false);
            this->m_temp_discarded = std::vector<std::size_t>(nb_fp, 0);
            this->m_chain_discarded = std::vector<std::size_t>(nb_fp, 0);
            this->m_atm_discarded = std::vector<std::size_t>(nb_fp, 0);
            this->m_htm_discarded = std::vector<std::size_t>(nb_fp, 0);
            this->m_hoh_discarded = std::vector<std::size_t>(nb_fp, 0);
            this->m_alt_discarded = std::vector<std::size_t>(nb_fp, 0);
            this->m_h_discarded = std::vector<std::size_t>(nb_fp, 0);

            std::size_t s_i = 0;
            for(auto& fp : this->m_loaded_file_paths) {

                std::filesystem::path file_path(fp);
                if (!std::filesystem::exists(file_path)) {
                    std::cerr << "File path: " << file_path << " does NOT exists." << std::endl;
                    continue;
                }

                this->m_file_exist[s_i] = true;

                cif::file file = cif::pdb::read(file_path);

                // cif "structure" are similar to sbl "models"
                //
                // when reading a model, a StructureOptions can be provided
                //   SkipHydrogen can either be 0 or 1
                //  it was decided to filter the db instead
                //
                // the model number is passed to the constructor
                // cifpp does not provide a wrapper whether its a nmr experiment
                // nonetheless: db.get("pdbx_nmr_exptl") != nullptr if nmr experiment
                auto &db = file.front();

                int nb_models = 1;
                if (db.get("pdbx_nmr_exptl") != nullptr) {
                    nb_models = db["pdbx_nmr_ensemble"].find1<int>(cif::all(), "conformers_submitted_total_number");
                }

                // Count hydrogen atoms to filter
                if (!m_loaded_hydrogens) {
                    m_h_discarded[s_i] = db["atom_site"].count(cif::key("type_symbol") == "H" or cif::key("type_symbol") == "D");
                }

                // Count high "temperature" atoms to filter
                m_temp_discarded[s_i] = db["atom_site"].count(cif::key("B_iso_or_equiv") > m_loaded_b_factor_limit);

                if(!m_loaded_chains.empty()) {
                    if (!m_loaded_chains[s_i].empty()) {
                        cif::condition condition;
                        for (std::string& c : m_loaded_chains[s_i]) {
                            cif::condition temp = cif::key("auth_asym_id") != c;
                            condition = operator and(std::move(condition), std::move(temp));
                        }
                        m_chain_discarded[s_i] = db["atom_site"].count(std::move(condition));
                    }
                }

                // Count water molecule atoms to filter
                if (!m_loaded_water) {
                    m_hoh_discarded[s_i] =  db["atom_site"].count(cif::key("auth_comp_id") == "HOH" or cif::key("auth_comp_id") == "H20" or cif::key("auth_comp_id") == "WAT");
                }

                // Count heteroatoms to filter
                if (!m_loaded_hetatms) {
                    m_htm_discarded[s_i] = db["atom_site"].count(cif::key("group_PDB") == "HETATM");
                }

                // Count alternate location atom to discard
                // TODO: not efficient, many calls to parse the whole datablock, an option would consist in extracting once the alternate atoms in a separate datablock
                if (m_loaded_occupancy_mode == OP_ALL) {
                    // By default, cif loads all atoms regardless of the occupancy factor
                    //do nothing
                } else if (m_loaded_occupancy_mode == OP_NONE) {
                    std::size_t nb = db["atom_site"].count(cif::key("label_alt_id") != ".");
                    m_alt_discarded[s_i] = nb;
                } else {
                    // get list of residues id with alternate atoms
                    std::set<std::string> res_with_alts;
                    for (const auto& res_id : db["atom_site"].find<std::string>(cif::key("label_alt_id") != ".", "label_seq_id")) {
                        res_with_alts.insert(res_id);
                    }
                    // for each residue get the list of atom with alternate location
                    for (const auto& res_id : res_with_alts) {
                        std::set<std::string> atom_with_alt;
                        for (const auto& atom_label : db["atom_site"].find<std::string>(cif::key("label_seq_id") == res_id and cif::key("label_alt_id") != ".", "label_atom_id")) {
                            atom_with_alt.insert(atom_label);
                        }
                        for (const auto& atom_id : atom_with_alt) {
                            // TODO: when MAX or MIN only one alternate should remain
                            // MAX : take the minimal B  factor, if equal, take the first one
                            // MIN : ?
                            //max policy
                            if (m_loaded_occupancy_mode == OP_MAX) {
                                auto max = db["atom_site"].find_max<double>("occupancy", cif::key("label_atom_id") == atom_id and cif::key("label_seq_id") == res_id and cif::key("label_alt_id") != ".");
                                std::size_t nb = db["atom_site"].count(cif::key("label_atom_id") == atom_id and cif::key("label_seq_id") == res_id and cif::key("label_alt_id") != "." and cif::key("occupancy") != max);
                                m_alt_discarded[s_i] += nb;
                            }
                            if (m_loaded_occupancy_mode == OP_MIN) {
                                auto min = db["atom_site"].find_min<double>("occupancy", cif::key("label_atom_id") == atom_id and cif::key("label_seq_id") == res_id and cif::key("label_alt_id") != ".");
                                std::size_t nb = db["atom_site"].count(cif::key("label_atom_id") == atom_id and cif::key("label_seq_id") == res_id and cif::key("label_alt_id") != "." and cif::key("occupancy") != min);
                                m_alt_discarded[s_i] += nb;
                            }
                        }
                    }
                }

                // Filter hydrogen atoms
                if (!m_loaded_hydrogens) {
                    m_atm_discarded[s_i] += db["atom_site"].erase(cif::key("type_symbol") == "H" or cif::key("type_symbol") == "D");
                }

                // Filter high "temperature" atoms
                m_atm_discarded[s_i] += db["atom_site"].erase(cif::key("B_iso_or_equiv") > m_loaded_b_factor_limit);

                // Filter atoms based on chain id (not residues)
                if(!m_loaded_chains.empty()) {
                    if (!m_loaded_chains[s_i].empty()) {
                        cif::condition condition;
                        for (std::string& c : m_loaded_chains[s_i]) {
                            cif::condition temp = cif::key("auth_asym_id") != c;
                            condition = operator and(std::move(condition), std::move(temp));
                        }
                        m_atm_discarded[s_i] += db["atom_site"].erase(std::move(condition));
                    }
                }

                // Filter water-molecules
                if (!m_loaded_water) {
                    m_atm_discarded[s_i] += db["atom_site"].erase(cif::key("auth_comp_id") == "HOH" or cif::key("auth_comp_id") == "H20" or cif::key("auth_comp_id") == "WAT");
                }

                // Filter hetatoms
                if (!m_loaded_hetatms) {
                    m_atm_discarded[s_i] += db["atom_site"].erase(cif::key("group_PDB") == "HETATM");
                }

                // Filter alternate location atoms
                // TODO: not efficient, many calls to parse the whole datablock, an option would consist in extracting once the alternate atoms in a separate datablock
                if (m_loaded_occupancy_mode == OP_ALL) {
                    // By default, cif loads all atoms regardless of the occupancy factor
                    //do nothing
                } else if (m_loaded_occupancy_mode == OP_NONE) {
                    m_atm_discarded[s_i] += db["atom_site"].erase(cif::key("label_alt_id") != ".");
                } else {
                    // get list of residues id with alternate atoms
                    std::set<std::string> res_with_alts;
                    for (const auto& res_id : db["atom_site"].find<std::string>(cif::key("label_alt_id") != ".", "label_seq_id")) {
                        res_with_alts.insert(res_id);
                    }
                    // for each residue get the list of atom with alternate location
                    for (const auto& res_id : res_with_alts) {
                        std::set<std::string> atom_with_alt;
                        for (const auto& atom_label : db["atom_site"].find<std::string>(cif::key("label_seq_id") == res_id and cif::key("label_alt_id") != ".", "label_atom_id")) {
                            atom_with_alt.insert(atom_label);
                        }
                        for (const auto& atom_id : atom_with_alt) {
                            //max policy
                            if (m_loaded_occupancy_mode == OP_MAX) {
                                auto max = db["atom_site"].find_max<double>("occupancy", cif::key("label_atom_id") == atom_id and cif::key("label_seq_id") == res_id and cif::key("label_alt_id") != ".");
                                m_atm_discarded[s_i] += db["atom_site"].erase(cif::key("label_atom_id") == atom_id and cif::key("label_seq_id") == res_id and cif::key("label_alt_id") != "." and cif::key("occupancy") != max);
                            }
                            if (m_loaded_occupancy_mode == OP_MIN) {
                                auto min = db["atom_site"].find_min<double>("occupancy", cif::key("label_atom_id") == atom_id and cif::key("label_seq_id") == res_id and cif::key("label_alt_id") != ".");
                                m_atm_discarded[s_i] += db["atom_site"].erase(cif::key("label_atom_id") == atom_id and cif::key("label_seq_id") == res_id and cif::key("label_alt_id") != "." and cif::key("occupancy") != min);
                            }
                        }
                    }
                }

                Molecular_system *system = new Molecular_system(s_i);

                //  pdbx_PDB_model_num starts at 1
                for (std::size_t m_i = 1; m_i <= nb_models; ++m_i) {

                    cif::mm::structure s(file, m_i);

                    typename Molecular_system::Model& model = system->get_or_create_model(m_i);
                    //  /////////////////////
                    // cif "polymers" are similar to sbl "chains"
                    // cif "monomers" are similar to sbl "residues"
                    //  /////////////////////
                    for (auto& p : s.polymers()) {
                        // get_auth_asym_id() Is the PDB chain ID according to cif documentation
                        // get_auth_asym_id() is a string while SBL expects a char

                        //TODO: how to handle PROPERLY empty chains (no residue = no atom?)
                        bool no_residue = true;
                        for (auto& m : p) {
                            if (!m.atoms().empty()) {
                                no_residue = false;
                                break;
                            }
                        }
                        if (no_residue) {
                            continue;
                        }

                        typename Molecular_system::Chain& chain = model.get_or_create_chain(p.get_auth_asym_id()[0]);
                        for (auto& m : p) {
                            //  /////////////////////
                            // cif "compound_id" match sbl "resname"
                            // cif "auth_seq_id" matches sbl "residue_sequence_number/index"
                            // cif "pdb_ins_code" matches sbl "insc"
                            // ///////////////////////

                            // Empty residues are not added to the Molecular_system
                            if (m.atoms().empty()) {
                                continue;
                            }
                            typename Molecular_system::Residue& residue = chain.get_or_create_residue(m.get_compound_id(), std::stoi(m.get_auth_seq_id()),  m.get_pdb_ins_code() == "" ? ' ' : m.get_pdb_ins_code()[0]);

                            for (auto& a : m.atoms()) {
                                // If an atom has one (or more) alternate locations its (their) addition to the Molecular_system is governed by the occupancy policy
                                add_cif_atom_to_sbl_residue(a, residue, false);
                            }
                        }
                    }
                    // cif "non_polymers" can be water
                    for (auto& p : s.non_polymers()) {
                        // auth_asym_id provides the chain ID (either A, B or C on 1vfb)
                        typename Molecular_system::Chain& chain = model.get_or_create_chain(p.get_auth_asym_id()[0]);
                        // libcifpp does the following, which is incompatible with original implementation of the Molecular_system relying on ' ' for default charater, this effect is reversed (mmcif documentation states that this variable is a char, not a string anyway):
                        // { "pdbx_PDB_ins_code", iCode == ' ' ? "" : std::string{ iCode } },
                        typename Molecular_system::Residue& residue = chain.get_or_create_residue(p.get_compound_id(), std::stoi(p.get_auth_seq_id()), p.get_pdb_ins_code() == "" ? ' ' : p.get_pdb_ins_code()[0]);
                        for (auto& a : p.atoms()) {
                            add_cif_atom_to_sbl_residue(a, residue, true);
                        }
                    }
                }
                m_molecular_systems.push_back(system);
                ++s_i;
            }
            return;
        }

        template <typename Molecular_system_>
        std::string
        T_Molecular_system_loader<Molecular_system_>::get_name(void) const {
            return "SBL::IO::T_Molecular_system_loader";
        }

        template <typename Molecular_system_>
        std::string
        T_Molecular_system_loader<Molecular_system_>::get_output_prefix(void) const {
            std::ostringstream prefix_oss;

            if(m_loaded_occupancy_mode != 2) {
                prefix_oss << "_p_" << m_loaded_occupancy_mode << "_";
            }

            //TODO: to finalize

            return prefix_oss.str();
        }

        template <typename Molecular_system_>
        void
        T_Molecular_system_loader<Molecular_system_>::check_validity(void) const
        {
            for (auto s : m_molecular_systems) {
                for (auto m = s->models_begin(); m != s->models_end(); ++m) {
                    //Count the number of residues, check that each residue has
                    //a C alpha, and compares the res ids to the number of
                    //residues.
                    std::set<int> res_ids;
                    for (auto r = m->residues_begin(); r != m->residues_end(); ++r) {
                        res_ids.insert(r->residue_sequence_number());

                        bool has_ca = false;
                        for (auto a = r->atoms_begin(); a != r->atoms_end(); ++a) {
                            if (a->atom_name().compare("CA")) {
                                has_ca = true;
                                break;
                            }
                        }
                        if (!has_ca) {
                            std::cerr << "Warning: " << r->residue_name() << " (" << r->residue_sequence_number() << ") has no c-alpha." << std::endl;
                        }

                    }
                    //Get the missing residues, if any
                    int ss = res_ids.size();
                    if(*res_ids.rbegin() > ss) {
                        std::ostringstream oss;
                        int id = 1;
                        for(auto it = res_ids.begin(); it != res_ids.end(); it++, id++) {
                            if(id < *it) {
                                oss << "(" << id << ", " << (*it-1) << ") ";
                                id = *it;
                            }
                        }
                        std::cerr << "Warning: missing residues in range(s) : " << oss.str() << std::endl;
                    }
                }
            }
        }

        template <typename Molecular_system_>
        inline const std::vector<Molecular_system_*>& T_Molecular_system_loader<Molecular_system_>::get_molecular_systems(void) const
        {
            return m_molecular_systems;
        }

        template <typename Molecular_system_>
        void
        T_Molecular_system_loader<Molecular_system_>::statistics(std::ostream& out) const
        {
            out << "Number of loaded PDB files: " << m_molecular_systems.size() << std::endl;
            out << "Details for each file:" << std::endl;

            unsigned i = 0;
            for(auto& file_path : m_loaded_file_paths)
            {
                out << "-- file " << (i+1) << " " << file_path << ":" << std::endl;
                out << "-- -- File exists: " << (m_file_exist[i] ? "Yes" : "No") << std::endl;
                if (!m_file_exist[i]) {
                    //Do nothing;
                } else {
                    out << "-- -- Number of models: " << m_molecular_systems[i]->number_of_models() << std::endl;
                    //Retrieve model with lowest idex
                    auto item = m_molecular_systems[i]->models().begin();
                    if (item != m_molecular_systems[i]->models().end()) {
                        out << "-- -- Number of loaded atoms (of model with lowest index): " << std::distance(item->second.atoms_begin(),  item->second.atoms_end()) << std::endl;
                    }
                    out << "-- -- Number of loaded SS bonds: " << m_molecular_systems[i]->number_of_ss_bonds() << std::endl;

                    //stats on discarded atoms / hetatoms / hydrogens
                    out << "-- -- Number of discarded waters (all models): " << m_hoh_discarded[i] << std::endl;
                    out << "-- -- Number of discarded hetatoms (all models): " << m_htm_discarded[i] << std::endl;
                    out << "-- -- Number of discarded hydrogens (all models): " << m_h_discarded[i] << std::endl;
                    out << "-- -- Number of discarded alternate location atoms (all models): " << m_alt_discarded[i] << std::endl;
                    out << "-- -- Number of actually discarded atoms (all models): " << m_atm_discarded[i] << std::endl;

                    // TODO: reinstate
                    // //if an atom has different alternate locations, we show it:
                    // if(this->m_altlocs[i].empty())
                    //     out << "-- -- No alternate location" << std::endl;
                    // else
                    // {
                    //     out << "-- -- " << this->m_altlocs[i].size() << " alternate locations:";
                    //     for(typename std::set<char>::const_iterator it = this->m_altlocs[i].begin(); it != this->m_altlocs[i].end(); it++)
                    //         out << " " << *it;
                    //     out << std::endl;
                    //     out << "-- -- Selected alternate location: " << this->m_selected_altlocs[i] << std::endl;
                    // }
                    // out << "-- -- Number of atoms with not null occupancy < 1: " << (this->m_atoms_not_full_occupancy[i].size() - this->m_atoms_null_occupancy[i]) << std::endl;
                    // out << "-- -- Number of atoms with null occupancy: " << this->m_atoms_null_occupancy[i] << std::endl;
                    // if(!this->m_atoms_not_full_occupancy[i].empty())
                    // {
                    //     for(unsigned j = 0; j < this->m_atoms_not_full_occupancy[i].size(); j++)
                    //         out << this->m_atoms_not_full_occupancy[i][j] << std::endl;
                    // }
                }
                ++i;
            }
        }


    } // namespace IO
} // namespace SBL
