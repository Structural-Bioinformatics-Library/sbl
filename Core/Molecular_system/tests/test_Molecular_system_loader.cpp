#include <SBL/IO/Molecular_system_loader.h>

#include <SBL/CSB/Molecular_system.h>
#include <SBL/CSB/Default_system_items.hpp>
#include <SBL/CSB/CGAL/EPIC_kernel_with_atom.h>

int main(int argc, char *argv[])
{
    if(argc != 2) {
        return -1;
    }

    std::string data_dir = argv[1];

    typedef SBL::CSB::Molecular_system<SBL::CSB::Default_system_items, SBL::CSB::EPIC_kernel_with_atom::Point_3> Molecular_system;
    typedef SBL::IO::T_Molecular_system_loader<Molecular_system> Molecular_system_loader;

    unsigned verbose = 0;
    {
        // Test opening different file formats
        Molecular_system_loader msl;
        msl.set_loaded_file_paths({data_dir + "1vfb.cif", data_dir + "1vfb.cif.gz", data_dir + "1vfb.pdb" , data_dir + "1vfb.pdb.gz", data_dir + "inexistent.cif"});

        bool b = msl.load(verbose, std::cout);
        if(!b) { return -1; }
    }

    {
        // Test opening a file containing a NMR experiment
        Molecular_system_loader msl;
        msl.set_loaded_file_paths({data_dir +  "6a5j.cif"});

        bool b = msl.load(verbose, std::cout);
        if (!b) { return -1; }

        std::vector<Molecular_system *> mss = msl.get_molecular_systems();
        if (mss.size() != 1) { return -1; }

        Molecular_system *ms = mss[0];
        if (ms->number_of_models() != 20) { return -1; }
    }

    {
        // Test filtering by model id
        Molecular_system_loader msl;
        msl.set_loaded_file_paths({data_dir + "6a5j.cif", data_dir + "1vfb.pdb"});
        // Fails because no model provided for 1vfb
        msl.set_loaded_models({{1,3}});
        bool b = msl.load(verbose, std::cout);
        if(b) { return -1; }
        // Works because models provided for 6a5j and 1vfb
        msl.set_loaded_models({{1,3}, {1}});
        b = msl.load(verbose, std::cout);
        if(!b) { return -1; }
        std::vector<std::size_t> exp_nb_atoms{109, 0, 109, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2731};
        std::vector<std::size_t> nb_atoms;
        // Retrieve the models and control the atom count
        for(auto* system : msl.get_molecular_systems()) {
            for(Molecular_system::Models_iterator model_i = system->models_begin(); model_i != system->models_end(); ++model_i) {
                nb_atoms.push_back((*model_i).number_of_atoms());
            }
        }
        if(exp_nb_atoms!=nb_atoms) { return -1; }
    }

    {
        // Test filtering by temperature
        Molecular_system_loader msl;
        // There are 11 atoms in the file
        msl.set_loaded_file_paths({data_dir + "test_data_1.pdb"});
        // 1. Hydrogens are not loaded by default (3 hydrogens are present in the file)
        msl.set_loaded_hydrogens(true);
        // 2. Using default temperature (numeric_limits::max)
        {
            bool b = msl.load(verbose, std::cout);
            if(!b) { return -1; }
            std::vector<std::size_t> exp_nb_atoms{11};
            std::vector<std::size_t> nb_atoms;
            // Retrieve the models and control the atom count
            for(auto* system : msl.get_molecular_systems()) {
                for(Molecular_system::Models_iterator model_i = system->models_begin(); model_i != system->models_end(); ++model_i) {
                    nb_atoms.push_back((*model_i).number_of_atoms());
                }
            }
            if(exp_nb_atoms!=nb_atoms) { return -1; }
        }

        // 2. Using a temperature factor only leaving 3 H atoms
        msl.set_loaded_b_factor_limit(21);
        {
            bool b = msl.load(verbose, std::cout);
            if(!b) { return -1; }
            std::vector<std::size_t> exp_nb_atoms{3};
            std::vector<std::size_t> nb_atoms;
            // Retrieve the models and control the atom count
            for(auto* system : msl.get_molecular_systems()) {
                for(Molecular_system::Models_iterator model_i = system->models_begin(); model_i != system->models_end(); ++model_i) {
                    nb_atoms.push_back((*model_i).number_of_atoms());
                }
            }
            if(exp_nb_atoms!=nb_atoms) { return -1; }
        }
    }

    {
        // Test filtering based on model id
        Molecular_system_loader msl;
        msl.set_loaded_file_paths({data_dir + "1zir.cif.gz"});
        msl.set_loaded_occupancy_mode(SBL::IO::Occ_pol::OP_NONE);
        msl.set_loaded_hydrogens(false);

        bool b = msl.load(verbose, std::cout);
        if(!b) {
            return -1;
        }
    }

    {
        // Test the different setters
        Molecular_system_loader msl;
        msl.set_loaded_file_paths({data_dir + "1zir.cif.gz"});
        msl.set_loaded_occupancy_mode(SBL::IO::Occ_pol::OP_ALL);
        msl.set_loaded_chains({{"A, B"}});
        //TODO this might fails if no model id provided (since not compulsory)
        msl.set_loaded_models({{1}});
        msl.set_loaded_water(true);
        msl.set_loaded_hydrogens(false);

        bool b = msl.load(verbose, std::cout);
        if(!b) {
            return -1;
        }
    }

    return 0;
}
