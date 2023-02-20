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
                auto n = atom_site.find(cif::key("label_atom_id") == "OXT").size();

                std::cout << "File contains " << atom_site.size() << " atoms;" << std::endl;

                for (const auto &[id, x, y, z] :
                             db["atom_site"].rows<std::string, double, double, double>("id", "Cartn_x", "Cartn_y", "Cartn_z"))
                {
                    std::cout << id << ' ' << x << ' ' << y << ' ' << z << std::endl;
                    typename Molecular_system::Atom a(x, y, z);

                }

                return;
            }
        }
    }
}
