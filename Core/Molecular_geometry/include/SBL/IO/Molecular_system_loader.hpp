#pragma once

#include <cif++/file.hpp>
#include <cif++/pdb/io.hpp>

namespace SBL {
    namespace IO {

        template <class Molecular_system>
        std::vector<std::string> Molecular_system_file_loader<Molecular_system>::s_file_names;

        template <class Molecular_system>
        std::string Molecular_system_file_loader<Molecular_system>::s_file_name_list = "";

        template <class Molecular_system>
        bool Molecular_system_file_loader<Molecular_system>::s_load_water = false;

        template <class Molecular_system>
        bool Molecular_system_file_loader<Molecular_system>::s_load_hetatms = false;

        template <class Molecular_system>
        bool Molecular_system_file_loader<Molecular_system>::s_load_hydrogens = false;

        template <class Molecular_system>
        char Molecular_system_file_loader<Molecular_system>::s_alternate_selected = ' ';

        template <class Molecular_system>
        unsigned Molecular_system_file_loader<Molecular_system>::s_occupancy_mode = 2;

        template <class Molecular_system>
        double Molecular_system_file_loader<Molecular_system>::s_water_B_factor_limit = 80;

        template <class Molecular_system>
        unsigned Molecular_system_file_loader<Molecular_system>::s_model_number = 1;

        template <class Molecular_system>
        unsigned Molecular_system_file_loader<Molecular_system>::s_pdb_checker = 0;

        template <class Molecular_system>
        std::vector<std::string> Molecular_system_file_loader<Molecular_system>::s_loaded_chains;


        //TODO: Dandling helper function (exported because in hpp), while we would better want that in a d->.
        // TODO : Should this be a specialization of a given Molecular_system ?
        template <typename Molecular_system>
        void add_cif_atom_to_sbl_residue(const cif::mm::atom& cif_atom, typename Molecular_system::Residue& sbl_residue, bool is_hetatm)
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

            // TODO : attempt to introduce a concept on members x, y, z (and awsociated constructor)
            typename Molecular_system::Atom atom(x, y, z, &sbl_residue);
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

        template<typename Molecular_system>
        Molecular_system_file_loader<Molecular_system>::Molecular_system_file_loader() {};

        // template <typename Molecular_system>
        // void
        // Molecular_system_file_loader<Molecular_system>::set_file_paths(const std::list<std::filesystem::path>& file_paths)
        // {
        //     this->file_paths = file_paths;
        // }

        template <typename Molecular_system>
        void
        Molecular_system_file_loader<Molecular_system>::set_file_names(const std::vector<std::string>& file_names)
        {
            this->s_file_names = file_names;
        }

        template <typename Molecular_system>
        void
        Molecular_system_file_loader<Molecular_system>::set_loaded_chains(const std::vector<std::string>& chains)
        {
            this->s_loaded_chains = chains;
        }

        template <typename Molecular_system>
        void
        Molecular_system_file_loader<Molecular_system>::set_load_water(bool b)
        {
            this->s_load_water = b;
        }

        template <typename Molecular_system>
        void
        Molecular_system_file_loader<Molecular_system>::set_load_hetatms(bool b)
        {
            this->s_load_hetatms = b;
        }

        template <typename Molecular_system>
        void
        Molecular_system_file_loader<Molecular_system>::set_load_hydrogens(bool b)
        {
            this->s_load_hydrogens = b;
        }

        template <typename Molecular_system>
        void
        Molecular_system_file_loader<Molecular_system>::set_water_B_factor_limit(double f)
        {
            this->s_water_B_factor_limit = f;
        }

        template <typename Molecular_system>
        void
        Molecular_system_file_loader<Molecular_system>::set_occupancy_mode(unsigned o)
        {
            this->s_occupancy_mode = o;
        }

        template <class Molecular_system>
        bool
        Molecular_system_file_loader<Molecular_system>::load(unsigned verbose, std::ostream& out)
        {
            std::string message;
            if(!this->check_options(message))
            {
                std::cerr << message << std::endl;
                return false;
            }

            this->build();

            if(this->s_pdb_checker > 0) {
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

        template <class Molecular_system>
        void
        Molecular_system_file_loader<Molecular_system>::clear(void)
        {
            for(unsigned i = 0; i < this->molecular_systems.size(); i++) {
                delete this->molecular_systems[i];
            }
            this->molecular_systems.clear();
        }

        template <class Molecular_system>
        void
        Molecular_system_file_loader<Molecular_system>::build(void)
        {
            this->clear();

            // TODO: SBL assumes ids are integers while the mmcif specs suggest chars are allowed : to verify
            std::size_t nb_files = this->s_file_names.size();
            this->m_file_exists = std::vector<bool>(nb_files, false);
            this->m_temp_discarded = std::vector<std::size_t>(nb_files, 0);
            this->m_chain_discarded = std::vector<std::size_t>(nb_files, 0);
            this->m_atm_discarded = std::vector<std::size_t>(nb_files, 0);
            this->m_htm_discarded = std::vector<std::size_t>(nb_files, 0);
            this->m_hoh_discarded = std::vector<std::size_t>(nb_files, 0);
            this->m_alt_discarded = std::vector<std::size_t>(nb_files, 0);
            this->m_h_discarded = std::vector<std::size_t>(nb_files, 0);

            std::size_t s_i = 0;
            for(auto& file_name : this->s_file_names) {

                std::filesystem::path file_path = std::filesystem::path(file_name);
                if (!std::filesystem::exists(file_path)) {
                    std::cerr << "File path: " << file_path << " does NOT exists." << std::endl;
                    continue;
                }

                this->m_file_exists[s_i] = true;

                cif::file file = cif::pdb::read(file_path);

                // cif "structure" are similar to sbl "models"
                //
                // when reading a model, a StructureOptions can be provided
                //   SkipHydrogen can either be 0 or 1
                //  it was decided to filter the db instead
                //
                // the model number is passed to the constructor
                // cifpp does not provide a wrapper whether its a nmr experiment
                // nonetheless: db["pdbx_nmr_exptl"] != db.back() if nmr experiment
                auto &db = file.front();

                int nb_models = 1;
                if (db["pdbx_nmr_exptl"] != db.back()) {
                    nb_models = db["pdbx_nmr_ensemble"].find1<int>(cif::all(), "conformers_submitted_total_number");
                }

                // Count hydrogen atoms to filter
                if (!this->s_load_hydrogens) {
                    this->m_h_discarded[s_i] = db["atom_site"].count(cif::key("type_symbol") == "H" or cif::key("type_symbol") == "D");
                }

                // Count high "temperature" atoms to filter
                this->m_temp_discarded[s_i] = db["atom_site"].count(cif::key("B_iso_or_equiv") > this->s_water_B_factor_limit);

                if (!this->s_loaded_chains.empty()) {
                    cif::condition condition;
                    for (std::string& c : this->s_loaded_chains) {
                        cif::condition temp = cif::key("auth_asym_id") != c;
                        condition = operator and(std::move(condition), std::move(temp));
                    }
                    this->m_chain_discarded[s_i] = db["atom_site"].count(std::move(condition));
                }

                // Count water molecule atoms to filter
                if (!this->s_load_water) {
                    this->m_hoh_discarded[s_i] =  db["atom_site"].count(cif::key("auth_comp_id") == "HOH" or cif::key("auth_comp_id") == "H20" or cif::key("auth_comp_id") == "WAT");
                }

                // Count heteroatoms to filter
                if (!this->s_load_hetatms) {
                    this->m_htm_discarded[s_i] = db["atom_site"].count(cif::key("group_PDB") == "HETATM");
                }

                // Count alternate location atom to discard
                // TODO: not efficient, many calls to parse the whole datablock, an option would consist in extracting once the alternate atoms in a separate datablock
                if (this->s_occupancy_mode == OP_ALL) {
                    // By default, cif loads all atoms regardless of the occupancy factor
                    //do nothing
                } else if (this->s_occupancy_mode == OP_NONE) {
                    std::size_t nb = db["atom_site"].count(cif::key("label_alt_id") != ".");
                    this->m_alt_discarded[s_i] = nb;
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
                            if (this->s_occupancy_mode == OP_MAX) {
                                auto max = db["atom_site"].find_max<double>("occupancy", cif::key("label_atom_id") == atom_id and cif::key("label_seq_id") == res_id and cif::key("label_alt_id") != ".");
                                std::size_t nb = db["atom_site"].count(cif::key("label_atom_id") == atom_id and cif::key("label_seq_id") == res_id and cif::key("label_alt_id") != "." and cif::key("occupancy") != max);
                                this->m_alt_discarded[s_i] += nb;
                            }
                            if (this->s_occupancy_mode == OP_MIN) {
                                auto min = db["atom_site"].find_min<double>("occupancy", cif::key("label_atom_id") == atom_id and cif::key("label_seq_id") == res_id and cif::key("label_alt_id") != ".");
                                std::size_t nb = db["atom_site"].count(cif::key("label_atom_id") == atom_id and cif::key("label_seq_id") == res_id and cif::key("label_alt_id") != "." and cif::key("occupancy") != min);
                                this->m_alt_discarded[s_i] += nb;
                            }
                        }
                    }
                }

                // Filter hydrogen atoms
                if (!this->s_load_hydrogens) {
                   this->m_atm_discarded[s_i] += db["atom_site"].erase(cif::key("type_symbol") == "H" or cif::key("type_symbol") == "D");
                }

                // Filter high "temperature" atoms
                this->m_atm_discarded[s_i] += db["atom_site"].erase(cif::key("B_iso_or_equiv") > this->s_water_B_factor_limit);

                // Filter atoms based on chain id (not residues)
                if (!this->s_loaded_chains.empty()) {
                    cif::condition condition;
                    for (std::string& c : this->s_loaded_chains) {
                        cif::condition temp = cif::key("auth_asym_id") != c;
                        condition = operator and(std::move(condition), std::move(temp));
                    }
                    this->m_atm_discarded[s_i] += db["atom_site"].erase(std::move(condition));
                }

                // Filter water-molecules
                if (!this->s_load_water) {
                    this->m_atm_discarded[s_i] += db["atom_site"].erase(cif::key("auth_comp_id") == "HOH" or cif::key("auth_comp_id") == "H20" or cif::key("auth_comp_id") == "WAT");
                }

                // Filter hetatoms
                if (!this->s_load_hetatms) {
                    this->m_atm_discarded[s_i] += db["atom_site"].erase(cif::key("group_PDB") == "HETATM");
                }

                // Filter alternate location atoms
                // TODO: not efficient, many calls to parse the whole datablock, an option would consist in extracting once the alternate atoms in a separate datablock
                if (this->s_occupancy_mode == OP_ALL) {
                    // By default, cif loads all atoms regardless of the occupancy factor
                    //do nothing
                } else if (this->s_occupancy_mode == OP_NONE) {
                    this->m_atm_discarded[s_i] += db["atom_site"].erase(cif::key("label_alt_id") != ".");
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
                            if (this->s_occupancy_mode == OP_MAX) {
                                auto max = db["atom_site"].find_max<double>("occupancy", cif::key("label_atom_id") == atom_id and cif::key("label_seq_id") == res_id and cif::key("label_alt_id") != ".");
                                this->m_atm_discarded[s_i] += db["atom_site"].erase(cif::key("label_atom_id") == atom_id and cif::key("label_seq_id") == res_id and cif::key("label_alt_id") != "." and cif::key("occupancy") != max);
                            }
                            if (this->s_occupancy_mode == OP_MIN) {
                                auto min = db["atom_site"].find_min<double>("occupancy", cif::key("label_atom_id") == atom_id and cif::key("label_seq_id") == res_id and cif::key("label_alt_id") != ".");
                                this->m_atm_discarded[s_i] += db["atom_site"].erase(cif::key("label_atom_id") == atom_id and cif::key("label_seq_id") == res_id and cif::key("label_alt_id") != "." and cif::key("occupancy") != min);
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
                    std::cerr << "number of polymers " << s.polymers().size() << std::endl;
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

                            typename Molecular_system::Residue& residue = chain.get_or_create_residue(m.get_compound_id(), std::stoi(m.get_auth_seq_id()), m.get_pdb_ins_code()[0]);

                            for (auto& a : m.atoms()) {
                                // If an atom has one (or more) alternate locations its (their) addition to the Molecular_system is governed by the occupancy policy
                                add_cif_atom_to_sbl_residue<Molecular_system>(a, residue, false);
                            }
                        }
                    }
                    // cif "non_polymers" can be water
                    for (auto& p : s.non_polymers()) {
                        // auth_asym_id provides the chain ID (either A, B or C on 1vfb)
                        typename Molecular_system::Chain& chain = model.get_or_create_chain(p.get_auth_asym_id()[0]);
                        typename Molecular_system::Residue& residue = chain.get_or_create_residue(p.get_compound_id(), std::stoi(p.get_auth_seq_id()), p.get_pdb_ins_code()[0]);
                        for (auto& a : p.atoms()) {
                            add_cif_atom_to_sbl_residue<Molecular_system>(a, residue, true);
                        }
                    }
                }
                this->molecular_systems.push_back(system);
                ++s_i;
            }
            return;
        }

        template <typename Molecular_system>
        void
        Molecular_system_file_loader<Molecular_system>::check_validity(void)
        {
            for (auto s : this->molecular_systems) {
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

        template <typename Molecular_system>
        inline const std::vector<Molecular_system*> Molecular_system_file_loader<Molecular_system>::get_molecular_systems(void) const
        {
            return this->molecular_systems;
        }

        template <typename Molecular_system>
        inline unsigned Molecular_system_file_loader<Molecular_system>::get_number_of_loaded_geometric_models(void) const
        {
            return this->molecular_systems.size();
        }

        //! Number of the model used in the PDB files.
        template<typename Molecular_system>
        inline unsigned Molecular_system_file_loader<Molecular_system>::get_model_number(void) const
        {
            return this->s_model_number;
        }
        //! SBL system containing the atoms of the loaded PDB file.
        //! \pre Only one PDB file name was given.
        template<typename Molecular_system>
        inline const typename Molecular_system::Model&
        Molecular_system_file_loader<Molecular_system>::get_geometric_model(void) const
        {
            return this->get_geometric_model(0, this->get_model_number());
        }

        //! n-th molecular model from the ith molecular system
        //! corresponding to the ith loaded PDB file (const).
        //! \pre there are at least (i+1) loaded PDB files.
        //! \pre there are at least n models in the i-th loaded PDB file.
        template<typename Molecular_system>
        inline const typename Molecular_system::Model&
        Molecular_system_file_loader<Molecular_system>::get_geometric_model(unsigned i, unsigned n) const
        {
            assert(i < this->get_number_of_loaded_geometric_models());
            assert(n <= this->molecular_systems[i]->number_of_models());
            return this->molecular_systems[i]->get_model(n);
        }

        template <class Molecular_system>
        boost::program_options::options_description
        Molecular_system_file_loader<Molecular_system>::add_options(void) const
        {
            boost::program_options::options_description options("PDB loader");
            options.add_options()
                    ("filename,f",
                            boost::program_options::value<std::vector<std::string> >(&this->s_file_names),
                            "PDB file name.")

                    ("filename-list",
                            boost::program_options::value<std::string>(&this->s_file_name_list)->default_value(""),
                            "File containing a list of PDB files.")

                    ("water",
                            boost::program_options::bool_switch(&this->s_load_water)->implicit_value(true)->default_value(true),
                            "Load water molecules (default is true).")

                    ("hetatoms",
                            boost::program_options::bool_switch(&this->s_load_hetatms)->implicit_value(true)->default_value(false),
                            "Load hetero-atoms (default is false).")

                    ("hydrogens",
                            boost::program_options::bool_switch(&this->s_load_hydrogens)->implicit_value(true)->default_value(false),
                            "Load hydrogens (default is false).")

                    ("alternate,a",
                            boost::program_options::value<char>(&this->s_alternate_selected)->default_value(' '),
                            "Alternate coordinates: alternative to be used (default is : first found is used).")

                    ("occupancy-policy,p",
                            boost::program_options::value<unsigned>(&this->s_occupancy_mode)->default_value(2),
                            "Selection policy for atoms with no alternate location and occupancy not equal to 1.\nAllowed values are:\n -p 1 (all) \n -p 2 (forbbiden, default)\n -p 3 (none)\n -p 4 (max)\n -p 5 (min)\n")

                    ("B-factor-limit,B",
                            boost::program_options::value<double>(&this->s_water_B_factor_limit)->default_value(80, "80"),
                            "Threshold for temperature factors (default max value is 80).")

                    ("model-number,m",
                            boost::program_options::value<unsigned>(&this->s_model_number)->default_value(1),
                            "Default ID of the model to be loaded from the PDB file (default is 1).")

                    ("load-chains",
                            boost::program_options::value<std::vector<std::string> >(&this->s_loaded_chains),
                            "Subset of chains to be loaded.")

                    ("pdb-checker",
                            boost::program_options::value<unsigned>(&this->s_pdb_checker)->default_value(0),
                            "Checks if the PDB is coherent. Allowed values are:\n 0 (no check, default) \n 1 (warning)\n 2 (error)");

            return options;
        }

        template <typename Molecular_system>
        void
        Molecular_system_file_loader<Molecular_system>::statistics(std::ostream& out)
        {
            out << "Number of loaded PDB files: " << this->get_number_of_loaded_geometric_models() << std::endl;
            out << "Details for each file:" << std::endl;

            for(unsigned i = 0; i < this->s_file_names.size(); ++i)
            {
                out << "-- file " << (i+1) << " " << this->s_file_names[i] << ":" << std::endl;
                out << "-- -- File exists: " << (this->m_file_exists[i] ? "Yes" : "No") << std::endl;
                if (!this->m_file_exists[i]) {
                    continue;
                }

                out << "-- -- Number of models: " << this->molecular_systems[i]->number_of_models() << std::endl;
                out << "-- -- Number of loaded atoms (of first model): " << std::distance(this->get_geometric_model(i, 1).atoms_begin(),  this->get_geometric_model(i, 1).atoms_end()) << std::endl;
                out << "-- -- Number of loaded SS bonds: " << this->molecular_systems[i]->number_of_ss_bonds() << std::endl;

                //stats on discarded atoms / hetatoms / hydrogens
                out << "-- -- Number of discarded waters (all models): " << this->m_hoh_discarded[i] << std::endl;
                out << "-- -- Number of discarded hetatoms (all models): " << this->m_htm_discarded[i] << std::endl;
                out << "-- -- Number of discarded hydrogens (all models): " << this->m_h_discarded[i] << std::endl;
                out << "-- -- Number of discarded alternate location atoms (all models): " << this->m_alt_discarded[i] << std::endl;
                out << "-- -- Number of actually discarded atoms (all models): " << this->m_atm_discarded[i] << std::endl;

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
        }
    } // namespace Models
} // namespace SBL
