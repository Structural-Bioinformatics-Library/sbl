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
            // for(unsigned i = 0; i < this->m_systems.size(); i++) {
            //     delete Base::this->m_systems[i];
            // }
            // Base::this->m_systems.clear();

            for(auto& file_path : this->file_paths) {

                cif::file file;
                file.load(file_path);

                auto& db = file.front();

                auto &atom_site = db["atom_site"];
                std::cout << "File contains " << atom_site.size() << " atoms;" << std::endl;

                // Each file may contain a list of Molecular systems
                Molecular_system system(0);
                typename Molecular_system::Model& model = system.get_or_create_model(0);
                typename Molecular_system::Chain& chain = model.get_or_create_chain('A');
                //typename Molecular_system
                for (const auto &[htm, id, a_id, a_alt_id, x, y, z, occ, charge] :
                             atom_site.rows<std::string, std::string, std::string, char, double, double, double, double, int>("group_PDB", "id", "label_atom_id", "label_alt_id", "Cartn_x", "Cartn_y", "Cartn_z", "occupancy", "pdbx_formal_charge"))
                {
                    //std::cout << id << ' ' << x << ' ' << y << ' ' << z <<  ' ' << occ << std::endl;
                    typename Molecular_system::Atom a(x, y, z);
                    a.atom_serial_number() = std::stoi(id);
                    a.occupancy() = occ;
                    a.atom_name() = a_id;
                    a.alternate_location() = a_alt_id;
                    a.charge() = charge;
                    if (htm == "ATOM") {
                        a.is_hetatm() = false;
                    } else {
                        a.is_hetatm() = true;
                    }
                }
                return;
            }
        }
    }
}
