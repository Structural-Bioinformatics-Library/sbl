//! \sbl_add_program_to_Applications{sbl-rmsd-flexible-proteins-kpax.exe, Given a set of homologous proteins and a sub-domain specification computes the combined RMSD between structures aligned with Kpax , Molecular_distances_flexible}

// xfc: include bug to be fixed: if not inlcuded, Molecular_view is missing. Molecular_view defined in the Atom_*_traits class...
//#include <SBL/Models/Atom_with_hierarchical_info_and_annotations_traits.hpp>

#include "Local_structural_comparison_kpax_traits.hpp"
#include "Local_structural_comparison_workflow.hpp"

//typedef SBL::Models::T_Atom_with_hierarchical_info_and_annotations_traits<>    Particle_traits;
//typedef T_Local_structural_comparison_kpax_traits<Particle_traits>           Kpax_Traits;
typedef T_Local_structural_comparison_kpax_traits<>                            Kpax_Traits;

typedef T_Local_structural_comparison_workflow<Kpax_Traits>                         Workflow;

int main(int argc, char *argv[])
{
  Workflow workflow("sbl-rmsd-flexible-proteins-kpax", "PDB Files, Kpax alignment");
  workflow.start(argc, argv);
  return 0;
}
