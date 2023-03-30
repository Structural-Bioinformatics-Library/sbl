#include <SBL/IO/Conformation_loader.h>

#include <SBL/CSB/Molecular_system.h>
#include <SBL/CSB/Default_system_items.hpp>
#include <SBL/CSB/CGAL/EPIC_kernel_with_atom.h>

//TODO: boost unit testing framework
int main(int argc, char *argv[])
{
    {
        typedef SBL::IO::T_Conformation_loader<SBL::IO::Default_conformation_builder> Conformation_loader;
        typedef typename Conformation_loader::Molecular_system_loader Molecular_system_loader;

        unsigned verbose = 0;
        {
            // Test opening different file formats
            Conformation_loader cl;
            Molecular_system_loader& mgl = cl.get_molecular_system_loader();
            mgl.set_loaded_file_paths({"./data/1vfb.cif", "./data/1vfb.cif.gz", "./data/1vfb.pdb" , "./data/1vfb.pdb.gz", "./data/inexistent.cif"});
            cl.load(verbose, std::cout);
        }

        {
            // Test opening a file containing a NMR experiment
            Conformation_loader cl;
            Molecular_system_loader& mgl = cl.get_molecular_system_loader();
            mgl.set_loaded_file_paths({ "./data/6a5j.cif"});
            cl.set_point_file_names({"./data/conformation_6a5j.txt"});
            cl.load(verbose, std::cout);

            for (auto& v_c : cl.get_conformations()) {
                std::cerr << v_c.size() << " ";
            }
            std::cerr << std::endl;
        }
    }

    return 0;
}
