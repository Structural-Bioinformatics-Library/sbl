//! \addExecutableToApplications{sbl-vorpack.exe, Computes the packing of atoms at a given interface, Space_filling_model_packing}

#include <SBL/Models/AB_label_traits.hpp>

#include "Space_filling_model_packing_traits.hpp"
#include "Space_filling_model_packing_manager.hpp"

typedef T_Space_filling_model_packing_traits<SBL::Models::AB_label_traits> Traits;
typedef T_Space_filling_model_packing_manager<Traits>                      Manager;

int main(int argc, char *argv[])
{
  std::string helper = "Not done.";
  Manager app("sbl-vorpack", helper);
  app.parse_command_line(argc, argv);
  app.run_application();

  return 0;
}
