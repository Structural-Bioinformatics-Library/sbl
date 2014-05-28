//! \addExecutableToApplications{sbl-vorpack.exe, Computes the packing of atoms at a given interface, Space_filling_model_packing}

#include <SBL/Models/AB_label_traits.hpp>

#include "Space_filling_model_packing_traits.hpp"
#include "Space_filling_model_packing_manager.hpp"

typedef T_Space_filling_model_packing_traits<SBL::Models::AB_label_traits>                 Space_filling_model_packing_traits;
typedef T_Space_filling_model_packing_manager<Space_filling_model_packing_traits>          Space_filling_model_packing_manager;

int main(int argc, char *argv[])
{
  std::string helper = "Not done.";
  Space_filling_model_packing_manager app("sbl-vorpack", helper);
  app.parse_command_line(argc, argv);
  app.run_application();

  return 0;
}
