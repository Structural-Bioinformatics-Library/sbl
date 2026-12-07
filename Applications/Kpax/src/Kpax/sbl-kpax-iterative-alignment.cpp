//! \sbl_add_program_to_Core{sbl-iterative-alignment-kpax.exe, An instantiation of the generic iterative structural alignment into the Kpax algorithm exploiting the K-score for seeding and the G-score for the iterations, Iterative_alignment}

//#include <SBL/Models/Atom_with_hierarchical_info_and_annotations_traits.hpp>

#include "Kpax_traits.hpp"
#include <SBL/CSB/Iterative_alignment_workflow.hpp> // used to be a local file included with ""

//typedef SBL::Models::T_Atom_with_hierarchical_info_and_annotations_traits<>    Particle_traits;
//typedef T_Kpax_traits<Particle_traits>                                         Kpax_traits;

typedef T_Kpax_traits<>                                                          Kpax_traits;
typedef SBL::CSB::T_Iterative_alignment_workflow<Kpax_traits>                  Workflow;

int main(int argc, char *argv[])
{
  Workflow workflow("sbl-kpax", "PDB/mmCIF Files");
  workflow.start(argc, argv);
  return 0;
}

