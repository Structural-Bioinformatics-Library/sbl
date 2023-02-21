#include "../../include/SBL/Models/MMCIF_file_loader.h"

typedef SBL::Models::T_MMCIF_file_loader<>  Molecular_geometry_loader;

int main(int argc, char *argv[])
{
    Molecular_geometry_loader mgl;
    std::list<std::filesystem::path> file_paths = {"/Users/clebreto/programming/abs/sbl/Models/MolecularGeometryLoader/tests/MolecularGeometryLoader/data/1vfb.cif"};
    mgl.set_file_paths(file_paths);
    mgl.build();
    return 0;
}
