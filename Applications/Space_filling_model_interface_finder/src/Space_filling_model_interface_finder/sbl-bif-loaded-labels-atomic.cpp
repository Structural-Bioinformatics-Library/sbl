//! \addExecutableToApplications{sbl-bif-loaded-labels-atomic.exe, List all binary interfaces in an input molecular complex induced by loaded labels from an input file, Space_filling_model_interface_finder}

#include "Space_filling_model_interface_finder_traits.hpp"
#include "Space_filling_model_interface_finder_workflow.hpp"
#include <SBL/Models/Default_atom_traits.hpp>
#include <SBL/Models/Loaded_label_traits.hpp>

typedef SBL::Models::Default_atom_with_epick_traits::Default_atoms_builder  ESBTL_particles_builder;
typedef T_Space_filling_model_interface_finder_traits<SBL::Models::Default_atom_with_epick_traits, 
						      ESBTL_particles_builder,
						      SBL::Models::Loaded_label_traits> Traits;
typedef T_Space_filling_model_interface_finder_workflow<Traits>                         Workflow;


int main(int argc, char *argv[])
{
  std::string specific_help = "This application is designed for the atomic level and loaded primitive labels.";
  Workflow workflow("sbl-bif-loaded-labels-label", specific_help);
  workflow.init();
  workflow.parse_command_line(argc, argv);
  workflow.start();

  return 0;
}

