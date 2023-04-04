#include <SBL/IO/Molecular_covalent_structure_loader.h>

int main(int argc, char *argv[])
{
    {
        typedef SBL::IO::T_Molecular_covalent_structure_loader<SBL::IO::Default_molecular_covalent_structure_builder> Molecular_covalent_structure_loader;

        std::string data_dir = "../../..//Molecular_geometry/tests/Molecular_geometry/data/";
        unsigned verbose = 0;
        {
            // Test opening a simple and repetitive pdb file with very small header
            Molecular_covalent_structure_loader mcsl;
            mcsl.set_loaded_file_paths({data_dir + "ala5.pdb"});
            mcsl.set_loaded_hydrogens(true);
            mcsl.load(verbose, std::cout);
        }

        {
            // Test opening different file formats
            Molecular_covalent_structure_loader mcsl;
            mcsl.set_loaded_file_paths({data_dir + "1vfb.cif", data_dir + "1vfb.cif.gz", data_dir + "1vfb.pdb" , data_dir + "1vfb.pdb.gz", data_dir + "inexistent.cif"});
            mcsl.load(verbose, std::cout);
        }

        {
            // Test opening a file containing a NMR experiment
            Molecular_covalent_structure_loader mcsl;
            mcsl.set_loaded_file_paths({ data_dir + "6a5j.cif"});
            mcsl.load(verbose, std::cout);
        }

        {
            // Test opening a file containing alternate locations
            Molecular_covalent_structure_loader mcsl;
            mcsl.set_loaded_file_paths({data_dir + "1zir.cif.gz"});
            mcsl.set_loaded_occupancy_mode(SBL::IO::Occ_pol::OP_NONE);
            mcsl.set_loaded_hydrogens(false);
            mcsl.load(verbose, std::cout);
        }

        {
            // Test the different setters
            Molecular_covalent_structure_loader mcsl;
            // Inherited
            mcsl.set_loaded_file_paths({data_dir + "1zir.cif.gz"});
            mcsl.set_loaded_occupancy_mode(SBL::IO::Occ_pol::OP_ALL);
            mcsl.set_loaded_chains({"A, B"});
            mcsl.set_loaded_models({1});
            mcsl.set_loaded_water(true);
            mcsl.set_loaded_hydrogens(false);
            // Added
            mcsl.set_allow_incomplete_chains(true);
            mcsl.set_coarse_level(1);
            mcsl.set_max_bond_distance(20.);
            mcsl.set_without_disulfide_bonds(true);

            mcsl.load(verbose, std::cout);
        }
    }

    return 0;
}
