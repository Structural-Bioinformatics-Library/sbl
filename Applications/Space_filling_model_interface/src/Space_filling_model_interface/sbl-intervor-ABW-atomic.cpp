#include <SBL/Models/Default_atom_traits.hpp>
#include <SBL/Models/AB_label_traits.hpp>
#include <SBL/Models/Water_label_traits.hpp>

#include "Space_filling_model_interface_manager.hpp"

//Traits class defining types about atoms
typedef SBL::Models::Default_atom_with_epick_traits       Particle_traits_base;
typedef SBL::Models::AB_label_traits                      Partner_labels_traits;
typedef SBL::Models::Water_label_traits                   Mediator_labels_traits;

typedef T_Space_filling_model_interface_traits<Particle_traits_base,
					       Partner_labels_traits,
					       Mediator_labels_traits> Traits;


typedef T_Space_filling_model_interface_manager<Traits>                Manager;

int main(int argc, char *argv[])
{
  Manager manager("sbl-intervor-ABW-atomic", "");
  manager.parse_command_line(argc, argv);
  manager.run_application();

  return 0;
}
