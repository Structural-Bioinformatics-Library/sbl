#include <SBL/IO/Molecular_covalent_structure_loader.h>

int main(int argc, char *argv[]) {

    if(argc != 2) {
        return -1;
    }

    std::string data_dir = argv[1];

    typedef SBL::IO::T_Molecular_covalent_structure_loader<SBL::IO::Default_molecular_covalent_structure_builder> Molecular_covalent_structure_loader;

    unsigned verbose = 3;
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
    return 0;
}
