//! \sbl_add_program_to_Applications{sbl-rmsd-flexible-conformations.exe, Given a set of conformations of the same protein and a sub-domain specification computes the combined RMSD, Molecular_distances_flexible}

//#include <SBL/Models/Atom_with_hierarchical_info_and_annotations_traits.hpp>

#include "Local_structural_comparison_identity_traits.hpp"
#include "Local_structural_comparison_workflow.hpp"

//typedef SBL::Models::T_Atom_with_hierarchical_info_and_annotations_traits<>    Particle_traits;
//typedef T_Local_structural_comparison_identity_traits<Particle_traits>                  Traits;
typedef T_Local_structural_comparison_identity_traits<>                  Traits;
typedef T_Local_structural_comparison_workflow<Traits>                         Workflow;

int main(int argc, char *argv[])
{
  Workflow workflow("sbl-rmsd-flexible-conformations", "PDB Files");
  workflow.set_module_for_conformations();
  workflow.start(argc, argv);
  return 0;
}
