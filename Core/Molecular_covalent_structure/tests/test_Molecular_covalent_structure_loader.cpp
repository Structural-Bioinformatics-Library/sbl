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
        mcsl.set_coarse_level(0);

        bool b = mcsl.load(verbose, std::cout);

        if(!b) { std::cerr << __LINE__ << std::endl; return -1; }

        if (mcsl.get_molecular_covalent_structures().size() != 1) { return -1;}

        auto& mcs = mcsl.get_molecular_covalent_structures()[0];

        for(auto it = mcs.particles_begin(false); it != mcs.particles_end(false); ++it) {
            // Embedded particles of the Default_molecular_covalent_structure_builder must have a non nullptr atom
            auto particle = mcs.get_graph()[*it];
            // std::cerr << "chain id: " << particle.chain_id <<  " res id: " << particle.res_id << " ins_code: " << particle.ins_code << " atom name: " << particle.atom_name << std::endl;
        }

    }
    {
        Molecular_covalent_structure_loader mcsl;
        mcsl.set_loaded_file_paths({data_dir + "1vfb.cif.gz"});
        mcsl.set_loaded_hydrogens(true);
        mcsl.set_coarse_level(0);

        bool b = mcsl.load(verbose, std::cout);

        if (!b) { return -1; }

    }
    return 0;
}
