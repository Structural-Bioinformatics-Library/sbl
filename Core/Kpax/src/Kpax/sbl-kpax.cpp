#include <SBL/Models/Atom_with_hierarchical_info_and_annotations_traits.hpp>

#include "Kpax_traits.hpp"
#include "Kpax_workflow.hpp"

#define DEBUG
typedef SBL::Models::T_Atom_with_hierarchical_info_and_annotations_traits<>    Particle_traits;

typedef T_Kpax_traits<Particle_traits>                                         Kpax_traits;

typedef T_Kpax_workflow<Kpax_traits>                                           Workflow;

int main(int argc, char *argv[])
{
  Workflow workflow("sbl-kpax", "PDB Files");
  workflow.start(argc, argv);
  return 0;
}

