//! \addExecutableToApplications{sbl-vorshell-bp-IGAgW-fine-grained-atomic-outside-interface.exe, Compute the Atom Shelling Trees of atoms at a IG-Ag molecular interface with hierarchical decomposition, Space_filling_model_shelling_diagram_surface_encoding}

// #include <SBL/Models/Atom_with_flat_info_and_annotations_traits.hpp>
#include <SBL/Models/Atom_with_hierarchical_info_and_annotations_traits.hpp>
#include <SBL/Models/IGAg_fine_grained_label_traits.hpp>
#include <SBL/Models/Water_label_traits.hpp>
#include "Space_filling_model_shelling_diagram_surface_encoding_traits_extra_stats.hpp"
#include "Space_filling_model_shelling_diagram_surface_encoding_workflow_extra_stats.hpp"

// typedef SBL::Models::T_Atom_with_flat_info_and_annotations_traits<>          Particle_traits_base;
typedef SBL::Models::T_Atom_with_hierarchical_info_and_annotations_traits<>  Particle_traits_base;
typedef SBL::Models::IGAg_fine_grained_label_traits                          Partner_labels_traits;
typedef SBL::Models::Water_label_traits                                      Mediator_labels_traits;
typedef Particle_traits_base::Annotator_default                              Particle_annotator;
// typedef Particle_traits_base::Atom_with_flat_infos_builder                   Particles_builder;
typedef Particle_traits_base::Atom_with_hierarchical_infos_builder           Particles_builder;

// first template parameter: a patch consists in all atoms (not only at interface)
typedef T_Space_filling_model_shelling_diagram_surface_encoding_traits_extra_stats<false,
										   Particle_traits_base,
										   Partner_labels_traits,
										   Mediator_labels_traits,
										   Particle_annotator,
										   Particles_builder>  Traits;

typedef T_Space_filling_model_shelling_diagram_surface_encoding_workflow_extra_stats<Traits>                Workflow;

int main(int argc, char *argv[])
{
  std::string helper = "Not done.";
  Workflow workflow("sbl-vorshell-bp-IGAgW-fine-grained-atomic-outside-interface", helper);
  workflow.start(argc, argv);

  return 0;
}
