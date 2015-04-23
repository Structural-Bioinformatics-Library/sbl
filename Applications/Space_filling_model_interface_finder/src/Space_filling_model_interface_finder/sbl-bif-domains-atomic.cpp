//! \sbl_add_executable_to_Applications{sbl-bif-domains-atomic.exe, List all binary interfaces in an input molecular complex induced by loaded labels from an input file, Space_filling_model_interface_finder}

#include "Space_filling_model_interface_finder_traits.hpp"
#include "Space_filling_model_interface_finder_workflow.hpp"
#include <SBL/Models/Atom_with_flat_info_and_annotations_traits.hpp>
#include <SBL/Models/Domain_label_traits.hpp>

typedef SBL::Models::Atom_with_flat_info_and_annotations_traits_epick                           Particle_traits_base;
typedef SBL::Models::Domain_label_traitsr                                               Partner_labels_traits;
typedef Particle_traits_base::Atom_with_flat_infos_builder                                     Particles_builder;
typedef Particle_traits_base::Annotator_default                                         Particle_annotator;

typedef T_Space_filling_model_interface_finder_traits<Particle_traits_base, 
						      Partner_labels_traits,
						      Particle_annotator,
						      Particles_builder>                Traits;
typedef T_Space_filling_model_interface_finder_workflow<Traits>                         Workflow;


int main(int argc, char *argv[])
{
  Workflow workflow("sbl-bif-domains-atomic", "This application is designed for the atomic level and each domain is considerated as a primitive label.");
  workflow.start(argc, argv);

  return 0;
}

