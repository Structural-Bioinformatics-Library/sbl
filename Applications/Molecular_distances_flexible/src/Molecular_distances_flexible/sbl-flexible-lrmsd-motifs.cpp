#include <SBL/Models/Atom_with_hierarchical_info_and_annotations_traits.hpp>

#include "Combined_lRMSD_traits.hpp"
#include "Combined_lRMSD_workflow.hpp"

typedef SBL::Models::T_Atom_with_hierarchical_info_and_annotations_traits<>    Particle_traits;

typedef T_Combined_lRMSD_traits<Particle_traits>                               Traits;

typedef T_Combined_lRMSD_workflow<Traits>                                      Workflow;

int main(int argc, char *argv[])
{
  Workflow workflow("sbl-local-comparison-lrmsd-combined", "PDB Files");
  workflow.start(argc, argv);
  return 0;
}
