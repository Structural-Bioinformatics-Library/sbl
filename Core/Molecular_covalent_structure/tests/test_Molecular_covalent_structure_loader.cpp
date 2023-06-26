#include <SBL/IO/Molecular_covalent_structure_loader.h>

int main(int argc, char *argv[]) {

    if(argc != 2) {
        return -1;
    }

    std::string data_dir = argv[1];

    typedef SBL::IO::T_Molecular_covalent_structure_loader<SBL::IO::Default_molecular_covalent_structure_builder> Molecular_covalent_structure_loader;

    unsigned verbose = 0;
    {
        // Test opening a simple and repetitive pdb file with very small header
        Molecular_covalent_structure_loader mcsl;
        mcsl.set_loaded_file_paths({data_dir + "ala5.pdb"});
        mcsl.set_loaded_hydrogens(true);

        bool b = mcsl.load(verbose, std::cout);
        if(!b) {
            return -1;
        }

        auto& mcs = mcsl.get_molecular_covalent_structures()[0][0];
        for(auto it = mcs.particles_begin(true); it != mcs.particles_end(true); ++it) {
            // Embedded particles of the Default_molecular_covalent_structure_builder must have a non nullptr atom
            if(mcs.get_graph()[*it].atom == nullptr) {
                return -1;
            }
        }
    }

    {
        // Test opening different file formats
        Molecular_covalent_structure_loader mcsl;
        mcsl.set_loaded_file_paths({data_dir + "1vfb.cif", data_dir + "1vfb.cif.gz", data_dir + "1vfb.pdb" , data_dir + "1vfb.pdb.gz", data_dir + "inexistent.cif"});
        bool b = mcsl.load(verbose, std::cout);
        if(!b) {
            return -1;
        }
    }

    {
        // Test opening a file containing a NMR experiment
        Molecular_covalent_structure_loader mcsl;
        mcsl.set_loaded_file_paths({ data_dir + "6a5j.cif"});
        bool b = mcsl.load(verbose, std::cout);
        if(!b) {
            return -1;
        }
    }

    {
        // Test opening a file containing alternate locations
        Molecular_covalent_structure_loader mcsl;
        mcsl.set_loaded_file_paths({data_dir + "1zir.cif.gz"});
        mcsl.set_loaded_occupancy_mode(SBL::IO::Occ_pol::OP_NONE);
        mcsl.set_loaded_hydrogens(false);
        bool b = mcsl.load(verbose, std::cout);
        if(!b) {
            return -1;
        }
    }

    {
        // Test the different setters
        Molecular_covalent_structure_loader mcsl;
        // Inherited
        mcsl.set_loaded_file_paths({data_dir + "1zir.cif.gz"});
        mcsl.set_loaded_occupancy_mode(SBL::IO::Occ_pol::OP_ALL);
        mcsl.set_loaded_chains({{"A, B"}});
        mcsl.set_loaded_models({{1}});
        mcsl.set_loaded_water(true);
        mcsl.set_loaded_hydrogens(false);
        // Added
        mcsl.set_allow_incomplete_chains(true);
        mcsl.set_coarse_level(1);
        mcsl.set_max_bond_distance(20.);
        mcsl.set_without_disulfide_bonds(true);

        bool b = mcsl.load(verbose, std::cout);
        if(!b) {
            return -1;
        }
    }
    return 0;
}
