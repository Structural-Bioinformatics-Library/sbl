#include <SBL/Models/Atom_with_flat_info_and_annotations_traits.hpp>
#include "../../include/SBL/Models/MMCIF_file_loader.h"

typedef SBL::Models::T_Atom_with_flat_info_and_annotations_traits<>        Particle_traits;
typedef Particle_traits::Annotator_default                                 Particle_annotator;
typedef SBL::Models::T_MMCIF_file_loader<Particle_traits::Molecular_system>  Molecular_geometry_loader;

int main(int argc, char *argv[])
{
    Molecular_geometry_loader mgl;
    std::list<std::filesystem::path> file_paths = {"/Users/clebreto/programming/abs/sbl/Models/MolecularGeometryLoader/tests/MolecularGeometryLoader/data/1cbs.cif"};
    mgl.set_file_paths(file_paths);
    mgl.build();
    return 0;
}
