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
    {
        // In this toy example, 4 particles are redudants under the default occupancy policy, leading to 32 particle to embeded
        // Also, the proline is the last residue but does not have the attributes of a last residue, namely no OXT, and nitrogen has no hydrogen attached
        Molecular_covalent_structure_loader mcsl;
        mcsl.set_loaded_file_paths({data_dir + "test_data_2.pdb"});
        mcsl.set_loaded_hydrogens(true);
        mcsl.set_loaded_water(false);
        mcsl.set_coarse_level(0);
        {
            bool b = mcsl.load(verbose, std::cout);

            if (!b) { return -1; }

            auto& mcs = mcsl.get_molecular_covalent_structures()[0];

            std::size_t exp_nb_connected_components = 2;
            std::vector<Molecular_covalent_structure_loader::Molecular_covalent_structure_builder::Molecular_covalent_structure::Particle_rep> ps;
            mcs.get_molecules(std::back_inserter(ps));
            std::size_t nb_connected_components = ps.size();

            if (nb_connected_components != exp_nb_connected_components) { std::cerr << __LINE__ << std::endl; return -1; }

            // The PRO presents 17 bonds
            // The GLN presents 19 bonds
            // The ASP presents 16 bonds
            // The first chain (ASP-PRO) counts 17 + 16 - 2 (covalent bond between residues), i.e. 31 bonds
            // The second chain count 19 bonds
            // Last residues are constructed with OXT by default, leading to ignoring the bond between the oxygen and hydrogen on the terminal C. Removing 2 from the previous count.
            // Leading to a total of 48 bonds.
            std::size_t exp_nb_bonds = 48;
            std::size_t nb_bonds = mcs.get_number_of_bonds();

            if (nb_bonds != exp_nb_bonds) { std::cerr << __LINE__ << std::endl; return -1; }

            //TODO Distance between ASP and PRO should lead to inconsistent chain
        }
        {
            mcsl.set_allow_incomplete_chains(true);

        }
    }
    return 0;
}
