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
        mcsl.set_loaded_water(true);
        mcsl.set_coarse_level(0);

        bool b = mcsl.load(verbose, std::cout);

        if(!b) { std::cerr << __LINE__ << std::endl; return -1; }

        if (mcsl.get_molecular_covalent_structures().size() != 1) { return -1;}

        auto& mcs = mcsl.get_molecular_covalent_structures()[0];

        std::size_t exp_nb_connected_components =1;        std::vector<Molecular_covalent_structure_loader::Molecular_covalent_structure_builder::Molecular_covalent_structure::Particle_rep> ps;
        mcs.get_molecules(std::back_inserter(ps));
        std::size_t nb_connected_components = ps.size();

        if (nb_connected_components != exp_nb_connected_components) { std::cerr << __LINE__ << std::endl; return -1; }

    }
    {
        Molecular_covalent_structure_loader mcsl;
        mcsl.set_loaded_file_paths({data_dir + "1vfb.cif.gz"});
        mcsl.set_loaded_hydrogens(true);
        mcsl.set_loaded_water(false);
        mcsl.set_coarse_level(0);

        bool b = mcsl.load(verbose, std::cout);

        if (!b) { return -1; }

        auto& mcs = mcsl.get_molecular_covalent_structures()[0];

        std::size_t exp_nb_connected_components = 3;        std::vector<Molecular_covalent_structure_loader::Molecular_covalent_structure_builder::Molecular_covalent_structure::Particle_rep> ps;
        mcs.get_molecules(std::back_inserter(ps));
        std::size_t nb_connected_components = ps.size();

        if (nb_connected_components != exp_nb_connected_components) { std::cerr << __LINE__ << std::endl; return -1; }

    }
    return 0;
}
