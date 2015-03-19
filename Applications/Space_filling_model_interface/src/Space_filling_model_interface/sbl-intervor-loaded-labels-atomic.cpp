//! \sbl_add_executable_to_Applications{sbl-intervor-loaded-labels-atomic.exe, Provide statistics on molecular interfaces with loaded labels from a file, Space_filling_model_interface}

#include <SBL/Models/Default_annotated_atom_traits.hpp>
#include <SBL/Models/Loaded_label_traits.hpp>
#include <SBL/Models/Water_label_traits.hpp>

#include "Space_filling_model_interface_traits.hpp"
#include "Space_filling_model_interface_workflow.hpp"

typedef SBL::Models::Default_annotated_atom_with_epick_traits              Particle_traits_base;
typedef SBL::Models::Loaded_label_traits                                   Partner_labels_traits;
typedef SBL::Models::Water_label_traits                                    Mediator_labels_traits;
typedef Particle_traits_base::Default_atoms_builder                        Particles_builder;

typedef Particle_traits_base::Annotator_default                            Annotations_loader;

typedef T_Space_filling_model_interface_traits<Annotations_loader,
					       Particle_traits_base,
					       Particles_builder,
					       Partner_labels_traits,
					       Mediator_labels_traits>      Traits;


typedef T_Space_filling_model_interface_workflow<Traits>                    Workflow;

int main(int argc, char *argv[])
{
  Workflow workflow("sbl-intervor-loaded-labels-atomic", "");
  workflow.start(argc, argv);

  return 0;
}
