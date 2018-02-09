#include <SBL/Models/Atom_with_hierarchical_info_and_annotations_traits.hpp>

#include "Iterative_Apurva_traits.hpp"
#include "Iterative_alignment_workflow.hpp"

typedef SBL::Models::T_Atom_with_hierarchical_info_and_annotations_traits<>    Particle_traits;

typedef T_Iterative_Apurva_traits<Particle_traits>                             Apurva_traits;

typedef T_Iterative_alignment_workflow<Apurva_traits>                          Workflow;

int main(int argc, char *argv[])
{
  Workflow workflow("sbl-iterative-apurva", "PDB Files");
  workflow.start(argc, argv);
  return 0;
}

