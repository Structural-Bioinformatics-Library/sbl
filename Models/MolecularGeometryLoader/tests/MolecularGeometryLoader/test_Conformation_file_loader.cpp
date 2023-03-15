#include "../../include/SBL/Models/Conformation_file_loader.h"

typedef SBL::Models::T_MMCIF_file_loader<> MMCIF_file_loader;
typedef SBL::Models::T_Conformation_loader<MMCIF_file_loader>  Conformation_loader;

int main(int argc, char *argv[])
{
    Molecular_geometry_loader mgl;
    std::vector<std::string> file_names = {"./data/1vfb.cif", "./data/6a5j.cif"};
    mgl.set_file_names(file_names);
    mgl.build();
    mgl.check_validity();
    mgl.statistics(std::cerr);

    return 0;
}
