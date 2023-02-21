#pragma once

#include <cif++/file.hpp>
#include <cif++/pdb/io.hpp>

namespace SBL {
    namespace Models {
        template<typename Molecular_system>
        T_MMCIF_file_loader<Molecular_system>::T_MMCIF_file_loader() {};

        template <class Molecular_system>
        void
        T_MMCIF_file_loader<Molecular_system>::set_file_paths(const std::list<std::filesystem::path>& file_paths)
        {
            this->file_paths = file_paths;
        }

        template <class Molecular_system>
        void
        T_MMCIF_file_loader<Molecular_system>::build(void)
        {
            // TODO : Check path exists
            for(auto& file_path : this->file_paths) {

                cif::file file;
                file.load(file_path);
                cif::mm::structure s(file);

                // std::cerr << "s.get_model_nr(): " << s.get_model_nr() << std::endl;
                // std::cerr << "s.branches().size(): " << s.branches().size() << std::endl;
                // std::cerr << "s.polymers().size(): " << s.polymers().size() << std::endl;
                // std::cerr << "s.non_polymers().size(): " << s.non_polymers().size() << std::endl;

                Molecular_system system(0);
                typename Molecular_system::Model& model = system.get_or_create_model(0);
                //  /////////////////////
                // cif "polymers" are similar to sbl "chains"
                // cif "monomers" are similar to sbl "residues"
                //  /////////////////////
                for (auto& p : s.polymers()) {
                    // std::cerr << "p.get_asym_id(): " << p.get_asym_id() << std::endl;
                    // The PDB chain ID according to cif documentation
                    // std::cerr << "p.get_auth_asym_id(): " << p.get_auth_asym_id() << std::endl;
                    // std::cerr << "p.get_entity_id(): " << p.get_entity_id() << std::endl;
                    typename Molecular_system::Chain& chain = model.get_or_create_chain(p.get_auth_asym_id()[0]);
                    for (auto& m : p) {
                        //  /////////////////////
                        // cif "compound_id" match sbl "resname"
                        // cif "auth_seq_id" matches sbl "residue_sequence_number/index"
                        // cif "pdb_ins_code" matches sbl "insc"
                        // ///////////////////////

                        // std::cerr << "m.get_seq_id() :" << m.get_seq_id() << std::endl;
                        // std::cerr << "m.get_auth_seq_id() :" << m.get_auth_seq_id() << std::endl;
                        // std::cerr << "m.get_compound_id() :" << m.get_compound_id() << std::endl;
                        // std::cerr << "m.get_entity_id() :" << m.get_entity_id() << std::endl;
                        // std::cerr << "m.get_pdb_ins_code() :" << m.get_pdb_ins_code() << std::endl;
                        typename Molecular_system::Residue& residue = chain.get_or_create_residue(m.get_compound_id(), std::stoi(m.get_auth_seq_id()), m.get_pdb_ins_code()[0]);
                        for (auto& a : m.atoms()) {
                            // const auto &[htm, id, a_id, a_alt_id, x, y, z, occ, temp, charge] = db[atom_id].get<std::string, std::string, std::string, char, double, double, double, double, int>("group_PDB", "id", "label_atom_id", "label_alt_id", "Cartn_x", "Cartn_y", "Cartn_z", "occupancy", "B_iso_or_equiv ", "pdbx_formal_charge");
                            // TODO : Check if number type of molecular system should be used here
                            double x = a.get_property_float("Cartn_x");
                            double y = a.get_property_float("Cartn_y");
                            double z = a.get_property_float("Cartn_z");
                            std::string id = a.get_property("id");

                            typename Molecular_system::Atom atom(x, y, z);
                            residue.add_atom(std::stoi(id), atom);

                        //     a.atom_serial_number() = std::stoi(id);
                        //     a.occupancy() = occ;
                        //     a.atom_name() = a_id;
                        //     a.alternate_location() = a_alt_id;
                        //     a.charge() = charge;
                        //     if (htm == "ATOM") {
                        //         a.is_hetatm() = false;
                        //     } else {
                        //         a.is_hetatm() = true;
                        //     }
                        //     a.temperature() = temp;
                        // }
                        }
                    }

                }
                // cif "non_polymers" might be water
                for (auto& p : s.non_polymers()) {
                    std::cerr << "p.is_water(): " << p.is_water() << std::endl;
                    std::cerr << p.atoms().size() << std::endl;
                }


                // auto& db = file.front();

                // auto &atom_site = db["atom_site"];
                // std::cout << "File contains " << atom_site.size() << " atoms;" << std::endl;

                // // Each file may contain a list of Molecular systems
                // typename Molecular_system::Chain& chain = model.get_or_create_chain('A');
                // //typename Molecular_system
                // for (const auto &[htm, id, a_id, a_alt_id, x, y, z, occ, temp, charge] :
                //              atom_site.rows<std::string, std::string, std::string, char, double, double, double, double, int>("group_PDB", "id", "label_atom_id", "label_alt_id", "Cartn_x", "Cartn_y", "Cartn_z", "occupancy", "B_iso_or_equiv ", "pdbx_formal_charge"))
                // {
                //     typename Molecular_system::Atom a(x, y, z);
                //     a.atom_serial_number() = std::stoi(id);
                //     a.occupancy() = occ;
                //     a.atom_name() = a_id;
                //     a.alternate_location() = a_alt_id;
                //     a.charge() = charge;
                //     if (htm == "ATOM") {
                //         a.is_hetatm() = false;
                //     } else {
                //         a.is_hetatm() = true;
                //     }
                //     a.temperature() = temp;
                // }
                return;
            }
        }
    }
}
