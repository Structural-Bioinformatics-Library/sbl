#pragma once

/** \file Conformations_file_loader.h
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
#include <SBL/Models/Conformation_traits_point_d.hpp>
#include <SBL/Models/Points_d_file_loader.hpp>

#include <SBL/IO/Conformation_builder_cartesian_default.h>
#include <SBL/IO/Molecular_system_loader.h>

#include <SBL/CSB/macros.h>

namespace SBL {
    namespace IO {
        /**
           \sbl_add_package_main_class{MolecularGeometryLoader, T_Conformations_file_loader,
           Application allowing to load conformations from a list of PDB / cif files using SBL\, or from a plain txt file listing the conformations as Point_d.,

           It combines the options from the SBL::IO::Molecular_system_loader and the SBL::Models::T_Points_d_file_loader

           \tparam ConformationBuilder Functor building a conformation from a dD point or a molecular model from the SBL.
           }
        */

        typedef Models::T_Conformation_builder_cartesian_default<CGAL::Cartesian_d<CSB::EPIC_kernel_with_atom::FT>::Point_d> Default_conformation_builder;

        template <class Conformation_builder_ = Default_conformation_builder>
        class T_Conformation_loader : public Loader_base
        {
        public:
            typedef Conformation_builder_ Conformation_builder;

        public:
            typedef CSB::Molecular_system<CSB::Default_system_items, typename CGAL::Simple_cartesian<typename  Models::T_Conformation_traits<typename Conformation_builder::Conformation>::FT>::Point_3> Molecular_system;
            typedef T_Molecular_system_loader<Molecular_system> Molecular_system_loader;

        private:
            typedef T_Conformation_loader<Conformation_builder> Self;
            typedef Loader_base Base;
            typedef typename Conformation_builder::Conformation Conformation;

        public:
            inline T_Conformation_loader(void);

        public:
            virtual boost::program_options::options_description add_options(void) const override;
            virtual bool check_options(std::string& message) const override;
            inline bool load(unsigned verbose, std::ostream& out) override;
            std::string get_output_prefix(void) const override;
            std::string get_name(void) const override;

            const std::vector<std::vector<Conformation>>& get_conformations(void) const;
            std::vector<std::vector<Conformation>>& get_conformations(void);

            Molecular_system_loader& get_molecular_system_loader(void);

            inline void statistics(std::ostream& out);

            //TODO: why here ? Should be externalized
            inline void save_conformations(void);

        public:
            SET_AND_GET_STATIC(point_file_names, std::vector<std::string>);
#ifdef SBL_WITH_GROMACS
            SET_AND_GET_STATIC(xtc_file_names, std::vector<std::string>);
#endif
            SET_AND_GET_STATIC(pdb_to_points, bool);

        private:
            std::string get_output_prefix_from_pdb(const std::string& file_name) const;
            std::string get_output_prefix_from_points(const std::string& file_name) const;

            void load_conformations_from_molecular_systems(void);
            void load_conformations_from_point_files(void);
#ifdef SBL_WITH_GROMACS
            void load_conformations_from_xtc_files(void);
#endif

        protected:
            DECLARE_STATIC(point_file_names, std::vector<std::string>);
#ifdef SBL_WITH_GROMACS
            DECLARE_STATIC(xtc_file_names, std::vector<std::string>);
#endif
            DECLARE_STATIC(pdb_to_points, bool);

            Molecular_system_loader m_molecular_system_loader;
            //TODO: there was a vector of builders before...
            Conformation_builder m_builder;
            std::vector<std::vector<Conformation>> m_conformations;
        }; // class T_Conformation_loader
    } // namespace IO
} // namespace SBL

#include "Conformation_loader.hpp"
