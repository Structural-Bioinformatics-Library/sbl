#include <SBL/Models/Default_atom_traits.hpp>
#include <SBL/Models/One_label_traits_modif.hpp>
#include <SBL/Models/Water_label_traits.hpp>

#include "Space_filling_model_packing_manager_one_partner.hpp"

typedef SBL::Models::Default_atom_with_epick_traits                        Particle_traits_base;
// typedef SBL::Models::Default_atom_with_exact_traits                        Particle_traits_base;
typedef SBL::Models::One_label_traits                                       Partner_labels_traits;
typedef SBL::Models::Water_label_traits                                    Mediator_labels_traits;
typedef SBL::Models::Default_atom_with_epick_traits::Default_atoms_builder Particles_builder;
// typedef SBL::Models::Default_atom_with_exact_traits::Default_atoms_builder Particles_builder;

typedef T_Space_filling_model_packing_traits<Particle_traits_base,
					     Partner_labels_traits,
					     Mediator_labels_traits,
					     Particles_builder>      Traits;
typedef T_Space_filling_model_packing_manager<Traits>                Manager;

int main(int argc, char *argv[])
{
  Manager manager("sbl-vorpack-pdb-one-partner", "Not done.");
  manager.parse_command_line(argc, argv);
  manager.run_application();
  manager.report_packing();

  return 0;
}
