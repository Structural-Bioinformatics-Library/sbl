#include <SBL/IO/Protein_representation_loader.h>

int main(int argc, char *argv[])
{
    {
        typedef SBL::IO::T_Protein_representation_loader<SBL::IO::Default_protein_representation> Protein_representation_loader;
        typedef typename Protein_representation_loader::Molecular_system_loader Molecular_system_loader;
        std::string data_dir = "../../..//Molecular_geometry/tests/Molecular_geometry/data/";
        unsigned verbose = 0;
        {
            // Test opening different file formats
            Protein_representation_loader prl;
            Molecular_system_loader& msl = prl.get_molecular_system_loader();
            msl.set_loaded_file_paths({data_dir + "1vfb.cif", data_dir + "1vfb.cif.gz", data_dir + "1vfb.pdb" , data_dir + "1vfb.pdb.gz", data_dir + "inexistent.cif"});
            prl.load(verbose, std::cout);
        }

        {
            // Test opening a file containing a NMR experiment
            Protein_representation_loader prl;
            Molecular_system_loader& msl = prl.get_molecular_system_loader();
            msl.set_loaded_file_paths({ data_dir + "6a5j.cif"});

            prl.load(verbose, std::cout);
        }

        {
            // Test opening a file containing alternate locations
            Protein_representation_loader prl;
            Molecular_system_loader& msl = prl.get_molecular_system_loader();
            msl.set_loaded_file_paths({data_dir + "1zir.cif.gz"});
            // TODO : not working, no atoms loaded
            // msl.set_loaded_occupancy_mode(SBL::IO::Occ_pol::OP_NONE);
            msl.set_loaded_hydrogens(false);

            prl.load(verbose, std::cout);
        }
    }

    return 0;
}
