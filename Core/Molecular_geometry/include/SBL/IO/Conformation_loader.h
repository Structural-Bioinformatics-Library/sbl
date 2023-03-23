#pragma once

/** \file Conformations_file_loader.hpp
    \brief Application allowing to load conformations from a list of PDB files using ESBTL, or from a plain txt file listing the conformations as Point_d.
    \author Frederic Cazals and Tom Dreyfus
    \details
    <b>Namespace</b>: None\n

    <b>Dependency level</b>: 0\n

    <b>Dependency list</b>: None\n

    <b>External Dependency list</b> :

*/

#ifdef SBL_WITH_GROMACS
#ifndef YY
#define SBL_UNDEFINED_YY_MACRO
#endif
#ifndef _GROMACS_XTCIO_H_
//#include <gromacs/xtcio.h>
#include <gromacs/fileio/xtcio.h>
//In new versions of gromacs, a YY macro is defined to be 1, messing
//with boost/quantity using a YY template parameter. We unset it if it
//exists and did not exist before
#ifdef SBL_UNDEFINED_YY_MACRO
#ifdef YY
#undef SBL_UNDEFINED_YY_MACRO
#undef YY
#endif
#endif
#endif
#endif

#include <boost/filesystem.hpp>

#include <CGAL/Cartesian_d.h>

#include <SBL/Models/Conformation_traits.hpp>
#include <SBL/Models/Points_d_file_loader.hpp>

#include <SBL/IO/Conformation_builder_cartesian_default.h>
#include <SBL/IO/Molecular_system_loader.h>

namespace SBL {
    namespace IO {
        /**
           \sbl_add_package_main_class{MolecularGeometryLoader, T_Conformations_file_loader,
           Application allowing to load conformations from a list of PDB / cif files using SBL\, or from a plain txt file listing the conformations as Point_d.,

           It combines the options from the SBL::IO::Molecular_system_loader and the SBL::Models::T_Points_d_file_loader

           \tparam ConformationBuilder Functor building a conformation from a dD point or a molecular model from the SBL.
           }
        */

        template <class Conformation_builder_ = T_Conformation_builder_cartesian_default<CGAL::Cartesian_d<EPIC_kernel_with_atom::FT>::Point_d>>
        class T_Conformations_file_loader : public Loader_base
        {
        public:
            typedef Conformation_builder_ Conformation_builder;

        private:
            typedef T_Conformations_file_loader<Conformation_builder> Self;
            typedef Loader_base Base;
            typedef typename Conformation_builder::Conformation Conformation;

        public:
            inline T_Conformations_file_loader(void);

            virtual boost::program_options::options_description add_options(void) const override;
            inline bool load(unsigned verbose = false, std::ostream& out = std::cout);
            inline std::string get_output_prefix(void) const;
            inline std::string get_name(void) const;

            inline void save_conformations(void);

        private:
            inline bool check_options(std::string& message) const;
            inline bool load_ensemble_from_pdb(const std::string& file_name);
            inline bool load_ensemble_from_points(const std::string& file_name);
#ifdef SBL_WITH_GROMACS
            inline bool load_ensemble_from_xtc(const std::string& file_name);
#endif

            inline void statistics(std::ostream& out);

        private:
            static std::vector<std::string> s_point_file_names;
#ifdef SBL_WITH_GROMACS
            static std::vector<std::string> s_xtc_file_names;
#endif
            static bool                     s_pdb_to_points;

            std::vector<Conformation> m_conformations;
        }; // class T_Conformations_file_loader
    } // namespace IO
} // namespace SBL

#include "Conformation_loader.hpp"
