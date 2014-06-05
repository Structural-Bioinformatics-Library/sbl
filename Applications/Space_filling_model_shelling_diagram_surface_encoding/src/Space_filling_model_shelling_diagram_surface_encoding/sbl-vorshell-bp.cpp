//! \addExecutableToApplications{sbl-vorshell-bp.exe, Compute the Atom Shelling Trees of atoms at a binary molecular interface, Space_filling_model_shelling_diagram_surface_encoding}

#include <SBL/Models/AB_label_traits.hpp>

#include "Space_filling_model_shelling_diagram_surface_encoding_traits.hpp"
#include "Space_filling_model_shelling_diagram_surface_encoding_manager.hpp"

typedef T_Space_filling_model_shelling_diagram_surface_encoding_traits<SBL::Models::AB_label_traits>  Traits;
typedef T_Space_filling_model_shelling_diagram_surface_encoding_manager<Traits>                       Manager;

int main(int argc, char *argv[])
{
  std::string helper = "Not done.";
  Manager app("sbl-vorshell-bp", helper);
  app.parse_command_line(argc, argv);
  app.run_application();

  return 0;
}

