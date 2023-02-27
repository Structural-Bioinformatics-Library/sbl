#pragma once

//TODO : include in SBL or better : understand the real (no) need for this...
#include "CGAL/EPIC_kernel_with_atom.h"

#include "Molecular_system.h"

namespace SBL
{
    namespace Models
    {
        template<typename Molecular_system = Molecular_system<SBL::Default_system_items,
                         SBL::CGAL::EPIC_kernel_with_atom::Point_3>>
        class T_MMCIF_file_loader {

        public:
            T_MMCIF_file_loader(void);
            void set_file_paths(const std::list<std::filesystem::path>&);
            void build(void);
            // TODO: Should this not be implemented at the Molecular_system level ?
            void check_validity(void);

        private:
            std::list<std::filesystem::path> file_paths;
            std::list<Molecular_system> molecular_systems;
        };
    }
}

#include "MMCIF_file_loader.hpp"
