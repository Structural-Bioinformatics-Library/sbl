#pragma once

#include <cif++/file.hpp>
#include <cif++/pdb/io.hpp>

namespace SBL {
    namespace Models {
        //TODO: Dandling helper function (exported because in hpp), while we would better want that in a d->.
        template <typename Molecular_system>
        void add_cif_atom_to_sbl_residue(const cif::mm::atom& cif_atom, typename Molecular_system::Residue& sbl_residue, bool is_hetatm)
        {
            // db[atom_id].get<std::string, std::string, std::string, char, double, double, double, double, int>("group_PDB", "id", "label_atom_id", "label_alt_id", "Cartn_x", "Cartn_y", "Cartn_z", "occupancy", "B_iso_or_equiv ", "pdbx_formal_charge");
            // Atom can be constructed with double type
            // TODO: Should the a converter to FT type be used here ?
            // get_property returns a default value if the key is absent
            // TODO: Should key be checked first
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
        T_MMCIF_file_loader<Molecular_system>::T_MMCIF_file_loader() {};

        template <typename Molecular_system>
        void
        T_MMCIF_file_loader<Molecular_system>::set_file_paths(const std::list<std::filesystem::path>& file_paths)
        {
            this->file_paths = file_paths;
        }

        template <class Molecular_system>
        void
        T_MMCIF_file_loader<Molecular_system>::build(void)
        {
            // TODO: SBL assumes ids are integers while the mmcif specs suggest chars are allowed
            for(auto& file_path : this->file_paths) {
                if (!std::filesystem::exists(file_path)) {
                    std::cerr << "File path: " << file_path << " does NOT exists." << std::endl;
                    continue;
                }

                cif::file file;
                file.load(file_path);
                cif::mm::structure s(file);

                Molecular_system system(0);
                typename Molecular_system::Model& model = system.get_or_create_model(0);
                //  /////////////////////
                // cif "polymers" are similar to sbl "chains"
                // cif "monomers" are similar to sbl "residues"
                //  /////////////////////
                for (auto& p : s.polymers()) {
                    // get_auth_asym_id() Is the PDB chain ID according to cif documentation
                    // get_auth_asym_id() is a string while SBL expects a char
                    typename Molecular_system::Chain& chain = model.get_or_create_chain(p.get_auth_asym_id()[0]);
                    for (auto& m : p) {
                        //  /////////////////////
                        // cif "compound_id" match sbl "resname"
                        // cif "auth_seq_id" matches sbl "residue_sequence_number/index"
                        // cif "pdb_ins_code" matches sbl "insc"
                        // ///////////////////////
                        typename Molecular_system::Residue& residue = chain.get_or_create_residue(m.get_compound_id(), std::stoi(m.get_auth_seq_id()), m.get_pdb_ins_code()[0]);
                        for (auto& a : m.atoms()) {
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
                return;
            }
        }
        template <typename Molecular_system>
        void
        T_MMCIF_file_loader<Molecular_system>::check_validity(void)
        {
            for (auto& s : this->molecular_systems) {
                for (auto m = s.models_begin(); m != s.models_end(); ++m) {
                    //Count the number of residues, check that each residue has
                    //a C alpha, and compares the res ids to the number of
                    //residues.
                    std::set<int> res_ids;
                    for (auto r = m->residues_begin(); r != m->residues_end(); ++r) {
                        res_ids.insert(r->residue_sequence_number());
                        bool has_ca = false;
                        for (auto a = r->atoms_begin(); a != r->atoms_end(); ++a) {
                            has_ca = (a->atom_name().compare("CA") == 0);
                            if (!has_ca) {
                                std::cerr << "Warning: " << r->residue_name() << " (" << r->residue_sequence_number() << ") has no c-alpha." << std::endl;
                            }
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
    } // namespace Models
} // namespace SBL
