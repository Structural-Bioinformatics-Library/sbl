//! \addExecutableToApplications{sbl-compatch.exe, Compare two Atom Shelling Trees of atoms at a binary molecular interface, Space_filling_model_shelling_diagram_comparison}

#include <SBL/Models/Default_atom_traits.hpp>

#include "Space_filling_model_shelling_diagram_comparison_traits.hpp"
#include "Space_filling_model_shelling_diagram_comparison_workflow.hpp"

typedef SBL::Models::Default_atom_with_epick_traits                                Particle_traits;


typedef T_Space_filling_model_shelling_diagram_comparison_traits<Particle_traits>  Traits;
typedef T_Space_filling_model_shelling_diagram_comparison_workflow<Traits>         Workflow;

int main(int argc, char *argv[])
{
  std::string helper = "";
  Workflow workflow("sbl-compatch", helper);
  workflow.init();
  workflow.parse_command_line(argc, argv);
  workflow.start();

  return 0;
}
