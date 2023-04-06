#include <SBL/IO/Molecular_system_loader.h>

#include <SBL/CSB/Molecular_system.h>
#include <SBL/CSB/Default_system_items.hpp>
#include <SBL/CSB/CGAL/EPIC_kernel_with_atom.h>

// TODO: wondering about whether defining default templates helps with anything...
//typedef SBL::IO::Molecular_system_loader<>  Molecular_geometry_loader;

int main(int argc, char *argv[])
{
    {
        typedef SBL::Molecular_system<SBL::Default_system_items, SBL::EPIC_kernel_with_atom::Point_3> Molecular_system;
        typedef SBL::IO::T_Molecular_system_loader<Molecular_system> Molecular_system_loader;

        unsigned verbose = 0;
        {
            // Test opening different file formats
            Molecular_system_loader mgl;
            mgl.set_loaded_file_paths({"./data/1vfb.cif", "./data/1vfb.cif.gz", "./data/1vfb.pdb" , "./data/1vfb.pdb.gz", "./data/inexistent.cif"});
            mgl.load(verbose, std::cout);
        }

        {
            // Test opening a file containing a NMR experiment
            Molecular_system_loader mgl;
            mgl.set_loaded_file_paths({ "./data/6a5j.cif"});
            mgl.load(verbose, std::cout);
        }

        {
            // Test opening a file containing alternate locations
            Molecular_system_loader mgl;
            mgl.set_loaded_file_paths({"./data/1zir.cif.gz"});
            mgl.set_loaded_occupancy_mode(SBL::IO::Occ_pol::OP_NONE);
            mgl.set_loaded_hydrogens(false);
            mgl.load(verbose, std::cout);
        }

        {
            // Test the different setters
            Molecular_system_loader mgl;
            mgl.set_loaded_file_paths({"./data/1zir.cif.gz"});
            mgl.set_loaded_occupancy_mode(SBL::IO::Occ_pol::OP_ALL);
            mgl.set_loaded_chains({{"A, B"}});
            mgl.set_loaded_models({1});
            mgl.set_loaded_water(true);
            mgl.set_loaded_hydrogens(false);

            mgl.load(verbose, std::cout);
        }
    }

    return 0;
}
