//! \sbl_add_program_to_Applications{sbl-rmsd-flexible-proteins-apurva.exe, Given a set of homologous proteins and a sub-domain specification computes the combined RMSD between structures aligned with Apurva , Molecular_distances_flexible}
//#include <SBL/Models/Atom_with_hierarchical_info_and_annotations_traits.hpp>

#include "Local_structural_comparison_apurva_traits.hpp"
#include "Local_structural_comparison_workflow.hpp"

//typedef SBL::Models::T_Atom_with_hierarchical_info_and_annotations_traits<>    Particle_traits;
//typedef T_Local_structural_comparison_apurva_traits<Particle_traits>           Traits;
typedef T_Local_structural_comparison_apurva_traits<>           Traits;
typedef T_Local_structural_comparison_workflow<Traits>                         Workflow;

int main(int argc, char *argv[])
{
  Workflow workflow("sbl-rmsd-flexible-proteins-apurva", "PDB Files, Apurva alignment");
  workflow.start(argc, argv);
  return 0;
}
