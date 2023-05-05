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
        if(!b) {
            return -1;
        }
    }

    {
        // Test opening a file containing a NMR experiment
        Molecular_system_loader msl;
        msl.set_loaded_file_paths({data_dir +  "6a5j.cif"});

        bool b = msl.load(verbose, std::cout);
        if (!b) {
            return -1;
        }

        std::vector<Molecular_system *> mss = msl.get_molecular_systems();
        if (mss.size() != 1) {
            return -1;
        }

        Molecular_system *ms = mss[0];
        if (ms->number_of_models() != 20) {
            return -1;
        }
    }

    {
        // Test opening a file containing alternate locations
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
        msl.set_loaded_models({1});
        msl.set_loaded_water(true);
        msl.set_loaded_hydrogens(false);

        bool b = msl.load(verbose, std::cout);
        if(!b) {
            return -1;
        }
    }

    return 0;
}
