#include <SBL/IO/Conformation_loader.h>

//TODO: boost unit testing framework
int main(int argc, char *argv[])
{
    typedef SBL::IO::T_Conformation_loader<SBL::IO::Default_conformation_builder> Conformation_loader;
    typedef typename Conformation_loader::Molecular_system_loader Molecular_system_loader;

    //TODO : data_dir is temporary until a nicer option is sorted out
    std::string data_dir = "../../../Molecular_system/tests/Molecular_system/data/";
    unsigned verbose = 0;
    {
        // Test opening different file formats
        Conformation_loader cl;
        Molecular_system_loader& mgl = cl.get_molecular_system_loader();
        mgl.set_loaded_file_paths({data_dir + "1vfb.cif", data_dir + "1vfb.cif.gz", data_dir + "1vfb.pdb" , data_dir + "1vfb.pdb.gz", data_dir + "inexistent.cif"});
        cl.load(verbose, std::cout);
    }

    {
        // Test opening a file containing a NMR experiment
        Conformation_loader cl;
        Molecular_system_loader& mgl = cl.get_molecular_system_loader();
        mgl.set_loaded_file_paths({data_dir + "6a5j.cif"});
        cl.set_point_file_names({data_dir + "conformation_6a5j.txt"});
        cl.load(verbose, std::cout);
    }
    return 0;
}
