//! \sbl_add_executable_to_Applications{sbl-bif-chains-atomic.exe, List all water mediated binary interfaces between chains of an input molecular complex, Space_filling_model_interface_finder}

#include "Space_filling_model_interface_finder_traits.hpp"
#include "Space_filling_model_interface_finder_workflow.hpp"
#include <SBL/Models/Chain_label_traits.hpp>
#include <SBL/Models/Atom_with_flat_info_and_annotations_traits.hpp>

#include <SBL/Models/Particle_annotator_collector.hpp>
#include <SBL/Models/Radius_annotator_for_particles_with_annotated_name.hpp>
#include <SBL/Models/Name_annotator_for_atoms.hpp>

typedef SBL::Models::Atom_with_flat_info_and_annotations_traits_epick                           Particle_traits_base;
typedef SBL::Models::Chain_label_traits                                                 Partner_labels_traits;
typedef Particle_traits_base::Annotator_default                                         Particle_annotator;
typedef Particle_traits_base::Atom_with_flat_infos_builder                                     Particles_builder;

typedef T_Space_filling_model_interface_finder_traits<Particle_traits_base, 
						      Partner_labels_traits,
						      Particle_annotator,
						      Particles_builder>                Traits;
typedef T_Space_filling_model_interface_finder_workflow<Traits>                         Workflow;


int main(int argc, char *argv[])
{
  Workflow workflow("sbl-bif-chains-atomic", "This application is designed for the atomic level, and each chain is considerated as a partner.");
  workflow.start(argc, argv);

  return 0;
}

