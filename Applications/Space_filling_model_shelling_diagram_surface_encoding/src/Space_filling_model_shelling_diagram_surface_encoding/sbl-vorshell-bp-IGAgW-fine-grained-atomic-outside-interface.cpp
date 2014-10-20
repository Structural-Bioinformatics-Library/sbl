//! \addExecutableToApplications{sbl-vorshell-bp-IGAgW-fine-grained-atomic-outside-interface.exe, Compute the Atom Shelling Trees of atoms at a IG-Ag molecular interface with hierarchical decomposition, Space_filling_model_shelling_diagram_surface_encoding}

#include <SBL/Models/Default_atom_traits.hpp>
#include <SBL/Models/IGAg_fine_grained_label_traits.hpp>
#include <SBL/Models/Water_label_traits.hpp>

#include "Space_filling_model_shelling_diagram_surface_encoding_traits_extra_stats.hpp"
#include "Space_filling_model_shelling_diagram_surface_encoding_workflow_extra_stats_outside_interface.hpp"

typedef SBL::Models::Default_atom_with_epick_traits                        Particle_traits_base;
typedef SBL::Models::IGAg_fine_grained_label_traits                        Partner_labels_traits;
typedef SBL::Models::Water_label_traits                                    Mediator_labels_traits;
typedef SBL::Models::Default_atom_with_epick_traits::Default_atoms_builder Particles_builder;

typedef T_Space_filling_model_shelling_diagram_surface_encoding_traits_extra_stats<Particle_traits_base,
									     Particles_builder,
									     Partner_labels_traits,
									     Mediator_labels_traits>      Traits;

typedef T_Space_filling_model_shelling_diagram_surface_encoding_workflow_extra_stats<Traits>                Workflow;

int main(int argc, char *argv[])
{
  std::string helper = "Not done.";
  Workflow workflow("sbl-vorshell-bp-IGAgW-fine-grained-atomic-outside-interface", helper);
  workflow.start(argc, argv);

  return 0;
}
