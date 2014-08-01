//! \addExecutableToApplications{sbl-vorshell-bp-IGAgW-atomic.exe, Compute the Atom Shelling Trees of atoms at a IG-Ag molecular interface, Space_filling_model_shelling_diagram_surface_encoding}

#include <SBL/Models/Default_atom_traits.hpp>
#include <SBL/Models/IGAg_label_traits.hpp>
#include <SBL/Models/Water_label_traits.hpp>

#include "Space_filling_model_shelling_diagram_surface_encoding_manager.hpp"

typedef SBL::Models::Default_atom_with_epick_traits                        Particle_traits_base;
// typedef SBL::Models::Default_atom_with_exact_traits                        Particle_traits_base;
typedef SBL::Models::IGAg_label_traits                                       Partner_labels_traits;
typedef SBL::Models::Water_label_traits                                    Mediator_labels_traits;
typedef SBL::Models::Default_atom_with_epick_traits::Default_atoms_builder Particles_builder;
// typedef SBL::Models::Default_atom_with_exact_traits::Default_atoms_builder Particles_builder;

typedef T_Space_filling_model_shelling_diagram_surface_encoding_traits<Particle_traits_base,
								       Partner_labels_traits,
								       Mediator_labels_traits,
								       Particles_builder>      Traits;
typedef T_Space_filling_model_shelling_diagram_surface_encoding_manager<Traits>                Manager;

int main(int argc, char *argv[])
{
  std::string helper = "Not done.";
  Manager manager("sbl-vorshell-bp-IGAgW-atomic", helper);
  manager.parse_command_line(argc, argv);
  manager.run_application();

  return 0;
}

