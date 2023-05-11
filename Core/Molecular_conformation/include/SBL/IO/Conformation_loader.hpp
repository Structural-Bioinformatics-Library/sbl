#pragma once

namespace SBL {
    namespace IO {

        template <class ConformationBuilder>
        std::vector<std::string>
        T_Conformation_loader<ConformationBuilder>::s_point_file_names = {};

#ifdef SBL_WITH_GROMACS
        template <class Conformation_builder_>
        std::vector<std::string>
        T_Conformation_loader<Conformation_builder_>::s_xtc_file_names = {};
#endif

        template <class Conformation_builder_>
        bool
        T_Conformation_loader<Conformation_builder_>::s_pdb_to_points = false;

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
        T_Conformation_loader<Conformation_builder_>::add_options(void) const {
            auto molecular_system_loader_options = m_molecular_system_loader.add_options();

            boost::program_options::options_description options("Conformations loader");
            options.add_options()
                    ("points-file",
                            boost::program_options::value<std::vector<std::string> >(&Self::s_point_file_names),
                            "File listing the conformations in Point_d format.")

#ifdef SBL_WITH_GROMACS
                    ("xtc-file",
                            boost::program_options::value<std::vector<std::string> >(&Self::s_xtc_file_names),
                            "File listing the conformations in xtc format (see Gromacs).")
#endif
                    ("save-ensembles",
                            boost::program_options::bool_switch(&Self::s_pdb_to_points)->implicit_value(true)->default_value(false),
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

            // for(unsigned i = 0; i < Self::s_point_file_names.size(); i++) {
            //     prefix_oss << this->get_output_prefix_from_points(Self::s_point_file_names[i]);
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

//             for(unsigned i = 0; i < Self::s_point_file_names.size(); i++)
//                 if(!this->check_options(Self::s_point_file_names[i], message))
//                     return false;
// #ifdef SBL_WITH_GROMACS
//             for(unsigned i = 0; i < Self::s_xtc_file_names.size(); i++)
//                 if(!this->check_options(Self::s_xtc_file_names[i], message))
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
            for (auto f : s_point_file_names) {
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
            for (auto f : s_xtc_file_names) {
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
            this)>load_conformations_from_xtc_files();
#endif

            if(verbose) {
                out << "Conformations File Loader statistics: " << std::endl;
                this->statistics(out);
            }

            if(Self::s_pdb_to_points) {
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
