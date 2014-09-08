//! \addExecutableToApplications{sbl-bif-chains-atomic.exe, List all water mediated binary interfaces between chains of an input molecular complex, Space_filling_model_interface_finder}

#include "Space_filling_model_interface_finder_traits.hpp"
#include "Space_filling_model_interface_finder_workflow.hpp"
#include <SBL/Models/Chain_label_traits.hpp>
#include <SBL/Models/Default_atom_traits.hpp>

typedef SBL::Models::Default_atom_with_epick_traits::Default_atoms_builder  ESBTL_particles_builder;
typedef T_Space_filling_model_interface_finder_traits<SBL::Models::Default_atom_with_epick_traits, 
						      ESBTL_particles_builder,
						      SBL::Models::Chain_label_traits>    Traits;
typedef T_Space_filling_model_interface_finder_workflow<Traits>                        Workflow;


int main(int argc, char *argv[])
{
  std::string specific_help = "This application is designed for the atomic level, and each chain is considerated as a partner.";
  Workflow workflow("sbl-bif-chains-atomic", specific_help);
  workflow.init();
  workflow.parse_command_line(argc, argv);
  workflow.start();

  return 0;
}

