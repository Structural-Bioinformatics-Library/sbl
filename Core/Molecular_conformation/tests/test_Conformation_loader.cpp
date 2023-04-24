#include <SBL/IO/Conformation_loader.h>

int main(int argc, char *argv[])
{
    if(argc != 2) {
        return -1;
    }

    std::string data_dir = argv[1];

    typedef SBL::IO::T_Conformation_loader<SBL::IO::Default_conformation_builder> Conformation_loader;
    typedef typename Conformation_loader::Molecular_system_loader Molecular_system_loader;

    unsigned verbose = 0;
    {
        // Test opening different file formats
        Conformation_loader cl;
        Molecular_system_loader& msl = cl.get_molecular_system_loader();
        msl.set_loaded_file_paths({data_dir + "1vfb.cif", data_dir + "1vfb.cif.gz", data_dir + "1vfb.pdb" , data_dir + "1vfb.pdb.gz", data_dir + "inexistent.cif"});

        bool b = cl.load(verbose, std::cout);
        if(!b) {
            return -1;
        }
    }

    {
        // Test opening a file containing a NMR experiment
        Conformation_loader cl;
        Molecular_system_loader& msl = cl.get_molecular_system_loader();
        msl.set_loaded_file_paths({data_dir + "6a5j.cif"});
        cl.set_point_file_names({data_dir + "conformation_6a5j.txt"});
        cl.load(verbose, std::cout);

        bool b = cl.load(verbose, std::cout);
        if(!b) {
            return -1;
        }
    }

    return 0;
}
