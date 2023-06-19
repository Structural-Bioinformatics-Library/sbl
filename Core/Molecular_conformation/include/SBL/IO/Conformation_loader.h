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

           It combines the options from the SBL::IO::Molecular_system_loader and the SBL::Models::T_Points_d_file_loader.
           To programmatically load a conformation from a PDB / mmCIF file, one must add the file to the molecular system loader : "conformation_loader.get_molecular_system_loader().set_loaded_file_paths({"path_to_my_file"});".
           To load from the application command line, PDB / mmCIF files can be added as : "-f "path_to_my_file""".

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
            /*!
             * @brief Default constructor.
             */
            inline T_Conformation_loader(void);

        public:
            /*!
             * \copydoc SBL::Modules::T_Module_option_description::add_options
             * @brief Adds options specific to the "Conformations loader" to the option parser and also as command line arguments.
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
             * @brief Load conformations.
             * @param verbose Verbosity level.
             * @param[out] out Output stream.
             * @return True if loading is successful, false otherwise.
             * This function loads the conformations.
             */
            inline bool load(unsigned verbose, std::ostream& out) override;
            /*!
             * \copydoc SBL::IO::Loader_base::get_name
             */
            std::string get_name(void) const override;
            /*!
             * @brief Prints statistics about the loaded conformations
             * @param[out] out Output stream for printing the statistics.
             */
            void statistics(std::ostream& out);
            /*!
             * @brief Get the vector of conformations.
             * @return A constant reference to the vector of conformations.
             */
            const std::vector<std::vector<Conformation>>& get_conformations(void) const;
            /*!
             * @brief Get the vector of conformations.
             * @return A reference to the vector of conformations.
             */
            std::vector<std::vector<Conformation>>& get_conformations(void);
            /*!
             * @brief Get the molecular system loader.
             * @return A reference to the molecular system loader.
             */
            Molecular_system_loader& get_molecular_system_loader(void);
            //TODO: why here ? Should be externalized
            /*!
             * @brief Save the loaded conformations in the current dir, with output_prefix as filename.
             */
            inline void save_conformations(void);

        public:
            SET_AND_GET(point_file_names, std::vector<std::string>);
#ifdef SBL_WITH_GROMACS
            SET_AND_GET(xtc_file_names, std::vector<std::string>);
#endif
            SET_AND_GET(pdb_to_points, bool);
        private:
            std::string get_output_prefix_from_pdb(const std::string& file_name) const;
            std::string get_output_prefix_from_points(const std::string& file_name) const;

            void load_conformations_from_molecular_systems(void);
            void load_conformations_from_point_files(void);
#ifdef SBL_WITH_GROMACS
            void load_conformations_from_xtc_files(void);
#endif

        protected:
            std::vector<std::string> m_point_file_names = {};
#ifdef SBL_WITH_GROMACS
            std::vector<std::string> m_xtc_file_names = {};
#endif
            bool m_pdb_to_points = false;

            Molecular_system_loader m_molecular_system_loader;
            //TODO: there was a vector of builders before...
            Conformation_builder m_builder;
        protected:
            std::vector<std::vector<Conformation>> m_conformations;
        }; // class T_Conformation_loader

        template <class Conformation_builder_>
        T_Conformation_loader<Conformation_builder_>::T_Conformation_loader(void) : Base()
        {}

        template <class Conformation_builder_>
        const std::vector<std::vector<typename Conformation_builder_::Conformation>>&
        T_Conformation_loader<Conformation_builder_>::get_conformations(void) const {
            return m_conformations;
        }

        template <class Conformation_builder_>
        std::vector<std::vector<typename Conformation_builder_::Conformation>>&
        T_Conformation_loader<Conformation_builder_>::get_conformations(void) {
            return m_conformations;
        }

        template <class Conformation_builder_>
        typename T_Conformation_loader<Conformation_builder_>::Molecular_system_loader&
        T_Conformation_loader<Conformation_builder_>::get_molecular_system_loader(void) {
            return m_molecular_system_loader;
        }

        template <class Conformation_builder_>
        boost::program_options::options_description
        T_Conformation_loader<Conformation_builder_>::add_options(void) {
            auto molecular_system_loader_options = m_molecular_system_loader.add_options();

            boost::program_options::options_description options("Conformations loader");
            options.add_options()
                    ("points-file",
                            boost::program_options::value<std::vector<std::string>>(&m_point_file_names),
                            "File listing the conformations in Point_d format.")

#ifdef SBL_WITH_GROMACS
                    ("xtc-file",
                            boost::program_options::value<std::vector<std::string>>(&m_xtc_file_names),
                            "File listing the conformations in xtc format (see Gromacs).")
#endif
                    ("save-ensembles",
                            boost::program_options::bool_switch(&m_pdb_to_points)->implicit_value(true)->default_value(false),
                            "Save each loaded ensemble in Point_d format in a plain text file.");
            molecular_system_loader_options.add(options);

            return molecular_system_loader_options;
        }

        template <class Conformation_builder_>
        std::string
        T_Conformation_loader<Conformation_builder_>::
        get_output_prefix(void) const
        {
            std::ostringstream prefix_oss;

            prefix_oss << m_molecular_system_loader.get_output_prefix();

            // for(unsigned i = 0; i < Self::m_point_file_names.size(); i++) {
            //     prefix_oss << this->get_output_prefix_from_points(Self::m_point_file_names[i]);
            // }

            return prefix_oss.str();
        }

        template <class Conformation_builder_>
        std::string
        T_Conformation_loader<Conformation_builder_>::
        get_name(void) const {
            return "SBL::IO::T_Conformation_loader";
        }

        template <class Conformation_builder_>
        bool
        T_Conformation_loader<Conformation_builder_>::
        check_options(std::string& message) const {
            m_molecular_system_loader.check_options(message);

//             for(unsigned i = 0; i < Self::m_point_file_names.size(); i++)
//                 if(!this->check_options(Self::m_point_file_names[i], message))
//                     return false;
// #ifdef SBL_WITH_GROMACS
//             for(unsigned i = 0; i < Self::m_xtc_file_names.size(); i++)
//                 if(!this->check_options(Self::m_xtc_file_names[i], message))
//                     return false;
// #endif

//             std::ostringstream oss;
//             oss << "Error: ";

            return true;
        }

        template <class Conformation_builder_>
        void
        T_Conformation_loader<Conformation_builder_>::
        load_conformations_from_molecular_systems() {
            for (auto system : m_molecular_system_loader.get_molecular_systems()) {
                m_conformations.push_back(std::vector<Conformation>());
                for (auto item : system->models()) {
                    std::vector<typename Models::T_Conformation_traits<typename Conformation_builder_::Conformation>::FT> coordinates;
                    for(typename Self::Molecular_system::Model::Atoms_iterator it = item.second.atoms_begin(); it != item.second.atoms_end(); ++it) {
                        coordinates.push_back((*it).x());
                        coordinates.push_back((*it).y());
                        coordinates.push_back((*it).z());
                    }
                    //TODO: super inefficient, Conformation_builder_cartesian_default returns a Conformatino copy, and copied into the vector of conformations, while Conformation_traits takes a reference
                    m_conformations.back().push_back(m_builder(coordinates.size(), coordinates.begin(), coordinates.end()));
                }
            }
            return;
        }

        template <class Conformation_builder_>
        void
        T_Conformation_loader<Conformation_builder_>::
        load_conformations_from_point_files() {
            typedef SBL::Models::T_Conformation_traits<Conformation> Conformation_traits;
            for (auto f : m_point_file_names) {
                m_conformations.push_back(std::vector<Conformation>());
                std::ifstream in(f.c_str());
                while(!in.eof()) {
                    Conformation p;
                    try {
                        std::string line;
                        std::getline(in, line);
                        if(line.size() < 2) {
                            continue;
                        }
                        std::istringstream iss(line);
                        iss >> p;
                        m_conformations.back().push_back(m_builder(Conformation_traits::dimension(p), Conformation_traits::begin(p), Conformation_traits::end(p)));
                    } catch(std::exception e) {
                        std::cerr << "Problem while parsing file: " << f << std::endl;
                    }
                }
            }
            return;
        }

#ifdef SBL_WITH_GROMACS
        template <class Conformation_builder_>
        void
        T_Conformation_loader<Conformation_builder_>::
        load_conformations_from_xtc_files() {
            for (auto f : m_xtc_file_names) {
                m_conformations.push_back(std::vector<Conformation>());
                t_fileio * in = open_xtc(f.c_str(), "r");
                int natoms;
                int64_t step;
                float time;
                matrix box;
                rvec* x;
                float prec;
                gmx_bool bOK;
                read_first_xtc(in, &natoms, &step, &time, box, &x, &prec, &bOK);
                while(read_next_xtc(in, natoms, &step, &time, box, x, &prec, &bOK)) {
                    try {
                        std::vector<FT> coordinates;
                        for(int i = 0; i < natoms; i++) {
                            coordinates.push_back(x[i][0]);
                            coordinates.push_back(x[i][1]);
                            coordinates.push_back(x[i][2]);
                        }
                        m_conformations.back().push_back(m_builder(coordinates.size(), coordinates.begin(), coordinates.end()));
                    } catch(std::exception e) {
                        std::cerr << "Problem while parsing file: " << f << std::endl;
                    }
                }
                close_xtc(in);
            }

            return;
        }
#endif

        template <class Conformation_builder_>
        void
        T_Conformation_loader<Conformation_builder_>::
        save_conformations(void) {
            std::size_t i = 0;
            for(auto& v_c : m_conformations) {
                std::ostringstream oss;
                oss << "conformation_" << this->get_output_prefix() << "__" << i << ".txt";
                std::ofstream out(oss.str().c_str());
                for(auto& c : v_c) {
                    out << c << std::endl;
                }
                out.close();
                ++i;
            }
        }

        template <class Conformation_builder_>
        bool
        T_Conformation_loader<Conformation_builder_>::
        load(unsigned verbose, std::ostream& out) {
            std::string message;
            if(!this->check_options(message)){
                std::cerr << message << std::endl;
                return false;
            }

            //TODO: might be nicer to embed the m_molecular_system_loader.load in the load_conformations_from_molecular_systems
            m_molecular_system_loader.load(verbose, out);
            this->load_conformations_from_molecular_systems();
            this->load_conformations_from_point_files();
#ifdef SBL_WITH_GROMACS
            this->load_conformations_from_xtc_files();
#endif

            if(verbose) {
                out << "Conformations File Loader statistics: " << std::endl;
                this->statistics(out);
            }

            if(Self::m_pdb_to_points) {
                if(verbose)
                    out << "Save loaded ensembles as plain text file listing Point_d..." << std::endl;
                this->save_conformations();
            }
            return true;
        }

        template <class Conformation_builder_>
        void
        T_Conformation_loader<Conformation_builder_>::
        statistics(std::ostream& out) {
            out << "Number of conformation ensembles (associated to molecular system) : " << m_conformations.size() << std::endl;
            out << "Details for each ensemble:" << std::endl;

            for(std::size_t i = 0; i < this->m_conformations.size(); ++i) {
                out << "-- ensemble " << (i + 1) << ":" << std::endl;
                out << "-- -- Number of conformations: " << m_conformations[i].size() << std::endl;
                out << "-- -- Dimensions of the conformations (associated to molecular model) : ";
                for(auto& c : m_conformations[i]) {
                    out << SBL::Models::T_Conformation_traits<Conformation>::dimension(c) << ", ";
                }
                out << std::endl;
            }
        }
    } // namespace IO
} // namespace SBL

#include "Conformation_loader.hpp"
