//! \addExecutableToApplications{sbl-intervor-IGAgW-fine-grained-atomic.exe, Provide statistics on a water mediated IG-Ag molecular interface\, hierarchically divided by L/H chain and individual CDR/FR, Space_filling_model_interface}

#include <SBL/Models/Default_atom_traits.hpp>
#include <SBL/Models/IGAg_fine_grained_label_traits.hpp>
#include <SBL/Models/Water_label_traits.hpp>

#include "Space_filling_model_interface_traits.hpp"
#include "Space_filling_model_interface_workflow.hpp"

typedef SBL::Models::Default_atom_with_epick_traits                        Particle_traits_base;
typedef SBL::Models::IGAg_fine_grained_label_traits                        Partner_labels_traits;
typedef SBL::Models::Water_label_traits                                    Mediator_labels_traits;
typedef SBL::Models::Default_atom_with_epick_traits::Default_atoms_builder Particles_builder;

typedef T_Space_filling_model_interface_traits<Particle_traits_base,
					       Particles_builder,
					       Partner_labels_traits,
					       Mediator_labels_traits>      Traits;


typedef T_Space_filling_model_interface_workflow<Traits>                    Workflow;

int main(int argc, char *argv[])
{
  Workflow workflow("sbl-intervor-IGAgW-fine-grained-atomic", "");
  workflow.start(argc, argv);

  return 0;
}
