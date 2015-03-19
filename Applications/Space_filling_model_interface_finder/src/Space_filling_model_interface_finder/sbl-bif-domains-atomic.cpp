//! \sbl_add_executable_to_Applications{sbl-bif-domains-atomic.exe, List all binary interfaces in an input molecular complex induced by loaded labels from an input file, Space_filling_model_interface_finder}

#include "Space_filling_model_interface_finder_traits.hpp"
#include "Space_filling_model_interface_finder_workflow.hpp"
#include <SBL/Models/Default_annotated_atom_traits.hpp>
#include <SBL/Models/Loaded_label_traits.hpp>

typedef SBL::Models::Default_annotated_atom_with_epick_traits                           Particle_traits_base;
typedef Particle_traits_base::Default_atoms_builder                                     Particles_builder;

typedef Particle_traits_base::Annotator_default                                         Annotations_loader;

typedef T_Space_filling_model_interface_finder_traits<Annotations_loader,
						      Particle_traits_base, 
						      Particles_builder,
						      SBL::Models::Loaded_label_traits> Traits;

typedef T_Space_filling_model_interface_finder_workflow<Traits>                         Workflow;


int main(int argc, char *argv[])
{
  Workflow workflow("sbl-bif-domains-atomic", "This application is designed for the atomic level and each domain is considerated as a primitive label.");
  workflow.start(argc, argv);

  return 0;
}

