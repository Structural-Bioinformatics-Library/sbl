//! \addExecutableToApplications{sbl-intervor-IGAgW-fine-grained-atomic.exe, Provide statistics on a water mediated IG-Ag molecular interface\, hierarchically divided by L/H chain and individual CDR/FR, Space_filling_model_interface}

#include <SBL/Models/Atom_with_flat_info_and_annotations_traits.hpp>
#include <SBL/Models/IGAg_fine_grained_label_traits.hpp>
#include <SBL/Models/Water_label_traits.hpp>

#include "Space_filling_model_interface_traits.hpp"
#include "Space_filling_model_interface_workflow.hpp"

typedef SBL::Models::T_Atom_with_flat_info_and_annotations_traits<>        Particle_traits_base;
typedef SBL::Models::IGAg_fine_grained_label_traits                        Partner_labels_traits;
typedef SBL::Models::Water_label_traits                                    Mediator_labels_traits;
typedef Particle_traits_base::Annotator_default                            Particle_annotator;
typedef Particle_traits_base::Atom_with_flat_infos_builder                 Particles_builder;

typedef T_Space_filling_model_interface_traits<Particle_traits_base,
					       Partner_labels_traits,
					       Mediator_labels_traits,
					       Particle_annotator,
					       Particles_builder>           Traits;
typedef T_Space_filling_model_interface_workflow<Traits>                    Workflow;

int main(int argc, char *argv[])
{
  Workflow workflow("sbl-intervor-IGAgW-fine-grained-atomic", "");
  workflow.start(argc, argv);

  return 0;
}
