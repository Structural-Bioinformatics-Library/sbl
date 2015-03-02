//! \sbl_add_executable_to_Applications{sbl-compatch.exe, Compare two Atom Shelling Trees of atoms at a binary molecular interface, Space_filling_model_shelling_diagram_comparison}

#include <SBL/Models/Default_annotated_atom_traits.hpp>

#include "Space_filling_model_shelling_diagram_comparison_traits.hpp"
#include "Space_filling_model_shelling_diagram_comparison_workflow.hpp"

typedef SBL::Models::Default_annotated_atom_with_epick_traits                                Particle_traits;


typedef T_Space_filling_model_shelling_diagram_comparison_traits<Particle_traits>  Traits;
typedef T_Space_filling_model_shelling_diagram_comparison_workflow<Traits>         Workflow;

int main(int argc, char *argv[])
{
  std::string helper = "";
  Workflow workflow("sbl-compatch", helper);
  workflow.start(argc, argv);

  return 0;
}
