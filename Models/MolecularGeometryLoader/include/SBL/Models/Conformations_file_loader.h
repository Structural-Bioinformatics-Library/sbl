#pragma once

#include <iostream>

//TODO : understand the real (no) need for this...
#include "CGAL/EPIC_kernel_with_atom.h"

#include <SBL/IO/Loader_base.hpp>
#include<SBL/Models/Conformation_traits.hpp>

#include "MMCIF_file_loader.h"
#include "Conformation_builder_cartesian_default.hpp"

namespace SBL
{
    namespace Models
    {
        template<class Conformation = CGAL::Cartesian_d<EPIC_kernel_with_atom::FT>::Point_d,
	      class ConformationBuilder = T_Conformation_builder_cartesian_default<Conformation>, >
        class T_Conformation_file_loader  : public T_MMCIF_file_loader<Molecular_system> {

        public:
            T_Conformation_file_loader_file_loader(void);

            void add_loader();

            void build_conformations(void);
            void clear_conformations(void);

            boost::program_options::options_description add_options(void) const;

        private:
            //TODO: change storage to pointers (are they copied / moved around ?)
            //std::vector<Molecular_system> molecular_systems;
            // TODO: weird construct, is it to match boost somewhat requirements ?
            std::vector<std::vector<Conformation>*> conformations;
        };
    }
}

#include "MMCIF_file_loader.hpp"
