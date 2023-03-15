#include "../../include/SBL/Models/MMCIF_file_loader.h"
#include "../../include/SBL/Models/Default_system_items.hpp"
#include "../../include/SBL/Models/CGAL/EPIC_kernel_with_atom.h"

// TODO: wondering about whether defining default templates helps with anything...
//typedef SBL::Models::T_MMCIF_file_loader<>  Molecular_geometry_loader;

typedef SBL::Molecular_system<SBL::Default_system_items, SBL::EPIC_kernel_with_atom::Point_3> Molecular_system;
typedef SBL::Models::T_MMCIF_file_loader<Molecular_system> Molecular_geometry_loader;

int main(int argc, char *argv[])
{
    {
        // Test opening different file format
        Molecular_geometry_loader mgl;

        // mgl.set_file_names({"./data/1vfb.cif", "./data/1vfb.cif.gz", "./data/1vfb.pdb" , "./data/1vfb.pdb.gz", "./data/inexistent.cif"});
        mgl.set_file_names({"./data/1vfb.cif", "./data/1vfb.cif.gz", "./data/inexistent.cif"});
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
        Molecular_geometry_loader mgl;
        mgl.set_file_names({ "./data/6a5j.cif"});
        mgl.build();
    }

    {
        // Test opening a file containing alternate locations
        Molecular_geometry_loader mgl;
        mgl.set_file_names({"./data/1zir.cif.gz"});
        mgl.set_occupancy_mode(SBL::Models::Occ_pol::OP_NONE);
        mgl.set_load_hydrogens(false);
        mgl.build();
        mgl.check_validity();
        mgl.statistics(std::cerr);
    }

    return 0;
}
