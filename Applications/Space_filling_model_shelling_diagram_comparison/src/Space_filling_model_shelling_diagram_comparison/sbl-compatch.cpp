//! \addExecutableToApplications{sbl-compatch.exe, Compare two Atom Shelling Trees of atoms at a binary molecular interface, Space_filling_model_shelling_diagram_comparison}

#include <SBL/Models/Default_atom_traits.hpp>

#include "Space_filling_model_shelling_diagram_comparison_traits.hpp"
#include "Space_filling_model_shelling_diagram_comparison_manager.hpp"

typedef SBL::Models::Default_atom_with_epick_traits                 Particle_traits;


typedef T_Space_filling_model_shelling_diagram_comparison_traits
<Particle_traits>                                                   Space_filling_model_shelling_diagram_comparison_traits;

typedef T_Space_filling_model_shelling_diagram_comparison_manager
<Space_filling_model_shelling_diagram_comparison_traits>            Space_filling_model_shelling_diagram_comparison_manager;

int main(int argc, char *argv[])
{
  std::string helper = "";
  Space_filling_model_shelling_diagram_comparison_manager app("sbl-compatch", helper);
  app.parse_command_line(argc, argv);
  app.run_application();

  return 0;
}
