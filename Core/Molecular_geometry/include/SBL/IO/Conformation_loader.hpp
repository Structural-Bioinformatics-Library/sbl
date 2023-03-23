#pragma once

namespace SBL {
    namespace IO {

        std::vector<std::string> Self::s_points_file_names;

#ifdef SBL_WITH_GROMACS
        std::vector<std::string> Self::s_xtc_file_names;
#endif

        Selfd::s_pdb_to_points = false;

        Self::T_Conformations_file_loader(void) : Base()
        {}

        boost::program_options::options_description
        Self::add_options(void) const {
            auto base_options = Base::add_options();

            boost::program_options::options_description options("Conformations loader");
            options.add_options()
                    ("points-file",
                            boost::program_options::value<std::vector<std::string> >(&Self::s_points_file_names),
                            "File listing the conformations in Point_d format.")

#ifdef SBL_WITH_GROMACS
                    ("xtc-file",
                            boost::program_options::value<std::vector<std::string> >(&Self::s_xtc_file_names),
                            "File listing the conformations in xtc format (see Gromacs).")
#endif
                    ("save-ensembles",
                            boost::program_options::bool_switch(&Self::s_pdb_to_points)->implicit_value(true)->default_value(false),
                            "Save each loaded ensemble in Point_d format in a plain text file.");
            base_options.add(options);

            return base_options;
        }

        template <class ConformationType, class ConformationBuilder, class Molecular_system>
        std::string
        T_Conformations_file_loader<ConformationType, ConformationBuilder, Molecular_system>::
        get_output_prefix_from_pdb(const std::string& file_name)const
        {
            boost::filesystem::path path(file_name);
            std::ostringstream prefix_oss;
            prefix_oss << "_pdb_files_"  << path.stem().string() << "_";
            return prefix_oss.str();
        }

        template <class ConformationType, class ConformationBuilder, class Molecular_system>
        std::string
        T_Conformations_file_loader<ConformationType, ConformationBuilder, Molecular_system>::
        get_output_prefix_from_points(const std::string& file_name)const
        {
            boost::filesystem::path path(file_name);
            std::ostringstream prefix_oss;
            prefix_oss << "_points_file_"  << path.stem().string() << "_";
            return prefix_oss.str();
        }

        template <class ConformationType, class ConformationBuilder, class Molecular_system>
        std::string
        T_Conformations_file_loader<ConformationType, ConformationBuilder, Molecular_system>::
        get_output_prefix(void)const
        {
            std::ostringstream prefix_oss;
            for(unsigned i = 0; i < Self::s_pdb_file_names.size(); i++)	prefix_oss << this->get_output_prefix_from_pdb(Self::s_pdb_file_names[i]);
            // xfc: adding chains spec in output prefix
            for(unsigned i = 0; i < Self::s_loaded_chains.size(); i++)  prefix_oss << "_chains_" << Self::s_loaded_chains[i];

            for(unsigned i = 0; i < Self::s_points_file_names.size(); i++)	prefix_oss << this->get_output_prefix_from_points(Self::s_points_file_names[i]);

            if(Self::s_load_water)
                prefix_oss << "_w_";
            if(Self::s_load_hetatms)
                prefix_oss << "_hetatms_";
            if(Self::s_load_hydrogens)
                prefix_oss << "_hydrogens_";
            if(Self::s_alternate_selected != ' ')
                prefix_oss << "_a_" << Self::s_alternate_selected << "_";
            if(Self::s_occupancy_mode > 1)
                prefix_oss << "_p_" << Self::s_occupancy_mode << "_";
            if(Self::s_water_B_factor_limit != 80)
                prefix_oss << "_B_" << Self::s_water_B_factor_limit << "_";

            return prefix_oss.str();
        }

        template <class ConformationType, class ConformationBuilder, class Molecular_system>
        std::string
        T_Conformations_file_loader<ConformationType, ConformationBuilder, Molecular_system>::
        get_name(void)const
        {
            return "SBL::IO::T_Conformations_file_loader";
        }

        template <class ConformationType, class ConformationBuilder, class Molecular_system>
        bool
        T_Conformations_file_loader<ConformationType, ConformationBuilder, Molecular_system>::
        check_options(const std::string& file_name, std::string& message)const
        {
            std::ostringstream oss;
            oss << "Error: ";
            if(file_name.compare("") == 0) {
                oss << " You have to provide a input file name.";
                message = oss.str();
                return false;
            } else {
                std::ifstream in(file_name.c_str());
                if(!in.is_open())
                {
                    oss << "Cannot open " << file_name << " .";
                    message = oss.str();
                    return false;
                }
                in.close();
            }

            return true;
        }

        template <class ConformationType, class ConformationBuilder, class Molecular_system>
        bool
        T_Conformations_file_loader<ConformationType, ConformationBuilder, Molecular_system>::
        check_options(std::string& message)const
        {
            for(unsigned i = 0; i < Self::s_pdb_file_names.size(); i++)
                if(!this->check_options(Self::s_pdb_file_names[i], message))
                    return false;
            for(unsigned i = 0; i < Self::s_points_file_names.size(); i++)
                if(!this->check_options(Self::s_points_file_names[i], message))
                    return false;

#ifdef SBL_WITH_GROMACS
            for(unsigned i = 0; i < Self::s_xtc_file_names.size(); i++)
                if(!this->check_options(Self::s_xtc_file_names[i], message))
                    return false;
#endif

            std::ostringstream oss;
            oss << "Error: ";

            if(Self::s_occupancy_mode > 5)
            {
                oss << " You have to specify a valid occupancy mode.";
                message = oss.str();
                return false;
            }

            if(Self::s_water_B_factor_limit <= 0)
            {
                oss << " You have to specify a positive temperature factor.";
                message = oss.str();
                return false;
            }

            return true;
        }

        template <class ConformationType, class ConformationBuilder, class Molecular_system>
        bool
        T_Conformations_file_loader<ConformationType, ConformationBuilder, Molecular_system>::
        load_ensemble_from_points(const std::string& file_name)
        {
            this->m_ensembles.push_back(Molecular_geometric_model_ensemble());
            std::ifstream in(file_name.c_str());
            this->m_builders.push_back(ConformationBuilder());
            while(!in.eof())
            {
                Molecular_geometric_model p;
                try
                {
                    std::string line;
                    std::getline(in, line);
                    if(line.size() < 2)
                        continue;
                    std::istringstream iss(line);
                    iss >> p;
                    this->m_ensembles.back().push_back(this->m_builders.back()(SBL::Models::T_Conformation_traits<ConformationType>::dimension(p),
                                    SBL::Models::T_Conformation_traits<ConformationType>::begin(p),
                                    SBL::Models::T_Conformation_traits<ConformationType>::end(p)));
                }
                catch(std::exception e)
                {
                    return false;
                }
            }

            return true;
        }

#ifdef SBL_WITH_GROMACS
        template <class ConformationType, class ConformationBuilder, class Molecular_system>
        bool
        T_Conformations_file_loader<ConformationType, ConformationBuilder, Molecular_system>::
        load_ensemble_from_xtc(const std::string& file_name)
        {
            this->m_builders.push_back(ConformationBuilder());
            this->m_ensembles.push_back(Molecular_geometric_model_ensemble());
            t_fileio * in = open_xtc(file_name.c_str(), "r");
            int natoms;
            int64_t step;
            float time;
            matrix box;
            rvec* x;
            float prec;
            gmx_bool bOK;
            read_first_xtc(in, &natoms, &step, &time, box, &x, &prec, &bOK);
            while(read_next_xtc(in, natoms, &step, &time, box, x, &prec, &bOK))
            {
                try
                {
                    std::vector<FT> coordinates;
                    for(int i = 0; i < natoms; i++)
                    {
                        coordinates.push_back(x[i][0]);
                        coordinates.push_back(x[i][1]);
                        coordinates.push_back(x[i][2]);
                    }
                    this->m_ensembles.back().push_back(this->m_builders.back()(coordinates.size(),
                                    coordinates.begin(),
                                    coordinates.end()));
                }
                catch(std::exception e)
                {
                    return false;
                }
            }
            close_xtc(in);

            return true;
        }
#endif

        template <class ConformationType, class ConformationBuilder, class Molecular_system>
        void
        T_Conformations_file_loader<ConformationType, ConformationBuilder, Molecular_system>::
        save_ensembles(void) {
            for(unsigned i = 0; i < this->m_conformations.size(); ++i) {
                std::ostringstream oss;
                oss << "conformation_" << this->get_output_prefix() << "__" << i << ".txt";
                std::ofstream out(oss.str().c_str());
                for(unsigned j = 0; j < this->get_geometric_model_ensemble(i).size(); j++)
                    out << this->get_geometric_model_ensemble(i)[j] << std::endl;
                out.close();
            }
        }

        template <class ConformationType, class ConformationBuilder, class Molecular_system>
        bool
        T_Conformations_file_loader<ConformationType, ConformationBuilder, Molecular_system>::
        load(unsigned verbose, std::ostream& out)
        {
            std::string message;
            if(!this->check_options(message)){
                std::cerr << message << std::endl;
                return false;
            }

            this->load_conformation_from_pdb(void);
            this->load_conformation_from_points(void);
#ifdef SBL_WITH_GROMACS
            this->load_conformation_from_xtc(void);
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

        template <class ConformationType, class ConformationBuilder, class Molecular_system>
        void
        T_Conformations_file_loader<ConformationType, ConformationBuilder, Molecular_system>::
        statistics(std::ostream& out) {
            out << "Number of loaded conformations ensembles: " << this->get_number_of_loaded_geometric_model_ensembles() << std::endl;
            out << "Details for each ensemble:" << std::endl;

            for(unsigned i = 0; i < this->get_number_of_loaded_geometric_model_ensembles(); i++) {
                out << "-- ensemble " << (i+1) << ":" << std::endl;
                out << "-- -- Dimension: " << SBL::Models::T_Conformation_traits<ConformationType>::dimension(this->get_geometric_model_ensemble(i).front()) << std::endl;
                out << "-- -- Number of conformations: " << this->get_geometric_model_ensemble(i).size() << std::endl;
            }
        }
    } // namespace IO
} // namespace SBL
