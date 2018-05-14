//! \sbl_add_program_to_Applications{sbl-rmsd-flexible-motifs.exe, TODO, Molecular_distances_flexible}

#include <SBL/Models/Atom_with_hierarchical_info_and_annotations_traits.hpp>

#include "Combined_RMSD_traits.hpp"
#include "Combined_RMSD_workflow.hpp"

typedef SBL::Models::T_Atom_with_hierarchical_info_and_annotations_traits<>    Particle_traits;

typedef T_Combined_RMSD_traits<Particle_traits>                               Traits;

typedef T_Combined_RMSD_workflow<Traits>                                      Workflow;

int main(int argc, char *argv[])
{
  Workflow workflow("sbl-rmsd-flexible-motifs", "PDB Files");
  workflow.start(argc, argv);
  return 0;
}
