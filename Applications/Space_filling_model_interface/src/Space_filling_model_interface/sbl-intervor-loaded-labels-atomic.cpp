//! \addExecutableToApplications{sbl-intervor-loaded-labels-atomic.exe, Provide statistics on molecular interfaces with loaded labels from a file, Space_filling_model_interface}

#include <SBL/Models/Default_atom_traits.hpp>
#include <SBL/Models/Loaded_label_traits.hpp>
#include <SBL/Models/Water_label_traits.hpp>

#include "Space_filling_model_interface_manager.hpp"

typedef SBL::Models::Default_atom_with_epick_traits                        Particle_traits_base;
typedef SBL::Models::Loaded_label_traits                                   Partner_labels_traits;
typedef SBL::Models::Water_label_traits                                    Mediator_labels_traits;
typedef SBL::Models::Default_atom_with_epick_traits::Default_atoms_builder Particles_builder;

typedef T_Space_filling_model_interface_traits<Particle_traits_base,
					       Partner_labels_traits,
					       Mediator_labels_traits,
					       Particles_builder>          Traits;


typedef T_Space_filling_model_interface_manager<Traits>                    Manager;

int main(int argc, char *argv[])
{
  Manager manager("sbl-intervor-loaded-labels-atomic", "");
  manager.parse_command_line(argc, argv);
  manager.run_application();

  return 0;
}
