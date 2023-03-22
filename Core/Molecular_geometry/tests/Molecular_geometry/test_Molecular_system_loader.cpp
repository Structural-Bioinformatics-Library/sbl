#include <SBL/IO/Molecular_system_loader.h>
#include <SBL/CSB/Default_system_items.hpp>
#include <SBL/CSB/CGAL/EPIC_kernel_with_atom.h>

// TODO: wondering about whether defining default templates helps with anything...
//typedef SBL::IO::Molecular_system_loader<>  Molecular_geometry_loader;

int main(int argc, char *argv[])
{
    {
        typedef SBL::Molecular_system<SBL::Default_system_items, SBL::EPIC_kernel_with_atom::Point_3> Molecular_system;
        typedef SBL::IO::Molecular_system_loader<Molecular_system> Molecular_system_loader;

        {
            // Test opening different file formats
            Molecular_system_loader mgl;

            mgl.set_file_names({"./data/1vfb.cif", "./data/1vfb.cif.gz", "./data/1vfb.pdb" , "./data/1vfb.pdb.gz", "./data/inexistent.cif"});
            mgl.build();

            //TODO: should be a helper function of the system
            mgl.check_validity();
            //TODO: could be a helper function
            mgl.statistics(std::cerr);

            std::vector<Molecular_system> systems;
            mgl.build<Molecular_system>(systems);
        }

        {
            // Test opening a file containing a NMR experiment
            Molecular_system_loader mgl;
            mgl.set_file_names({ "./data/6a5j.cif"});
            mgl.build();
            mgl.check_validity();
        }

        {
            // Test opening a file containing alternate locations
            Molecular_system_loader mgl;
            mgl.set_file_names({"./data/1zir.cif.gz"});
            mgl.set_occupancy_mode(SBL::IO::Occ_pol::OP_NONE);
            mgl.set_load_hydrogens(false);
            mgl.build();
            mgl.check_validity();
        }
    }

    return 0;
}
