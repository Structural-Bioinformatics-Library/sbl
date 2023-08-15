#include <SBL/IO/Protein_representation_loader.h>

int main(int argc, char *argv[]) {

    if(argc != 2) {
        return -1;
    }

    std::string data_dir = argv[1];

    typedef SBL::IO::T_Protein_representation_loader<SBL::IO::Default_protein_representation> Protein_representation_loader;
    typedef typename Protein_representation_loader::Molecular_covalent_structure_loader Molecular_covalent_structure_loader;

    unsigned verbose = 0;
    {
        // Test opening different file formats
        Protein_representation_loader prl;
        Molecular_covalent_structure_loader& mcsl = prl.get_molecular_covalent_structure_loader();
        mcsl.set_loaded_file_paths({data_dir + "1vfb.pdb", data_dir + "ala5.pdb", data_dir + "6a5j.cif"});
        prl.load(verbose, std::cout);

        if(prl.get_protein_representations().size() != 3) {
            return -1;
        }

        auto pr_0 = prl.get_protein_representations()[0];
        if(pr_0->get_number_of_chains() != 3) {
            return -1;
        }

        auto pr_1 = prl.get_protein_representations()[1];
        if(pr_1->get_number_of_chains() != 1) {
            return -1;
        }

        auto pr_2 = prl.get_protein_representations()[2];
        if(pr_2->get_number_of_chains() != 1) {
            return -1;
        }

    }

    return 0;
}
