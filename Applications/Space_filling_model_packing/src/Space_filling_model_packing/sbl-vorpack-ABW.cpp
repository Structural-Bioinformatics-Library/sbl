//! \sbl_add_executable_to_Applications{sbl-vorpack-ABW-atomic.exe, Compute the Atom Shelling Trees of atoms in a molecule for inspecting their packing properties, Space_filling_model_packing}

#include <SBL/Models/Default_annotated_atom_traits.hpp>
#include <SBL/Models/AB_label_traits.hpp>
#include <SBL/Models/Water_label_traits.hpp>

#include <SBL/Models/Particle_annotator_collector.hpp>
#include <SBL/Models/Radius_annotator_for_particles_with_annotated_name.hpp>
#include <SBL/Models/Name_annotator_for_atoms.hpp>

#include "Space_filling_model_packing_traits.hpp"
#include "Space_filling_model_packing_workflow.hpp"


typedef SBL::Models::Default_annotated_atom_with_epick_traits              Particle_traits_base;
typedef SBL::Models::AB_label_traits                                       Partner_labels_traits;
typedef SBL::Models::Water_label_traits                                    Mediator_labels_traits;
typedef Particle_traits_base::Default_atoms_builder                        Particles_builder;

typedef SBL::Models::T_Name_annotator_for_atoms<>                          Name_annotator;
typedef SBL::Models::T_Radius_annotator_for_particles_with_annotated_name
<Particle_traits_base::FT>                                                 Radius_annotator;
typedef SBL::Models::T_Particle_annotator_collector
<Name_annotator, Radius_annotator>                                         Annotations_loader;

typedef T_Space_filling_model_packing_traits<Annotations_loader,
					     Particle_traits_base,
					     Particles_builder,
					     Partner_labels_traits,
					     Mediator_labels_traits>       Traits;
typedef T_Space_filling_model_packing_workflow<Traits>                     Workflow;

int main(int argc, char *argv[])
{
  std::string helper = "Not done.";
  Workflow workflow("sbl-vorpack-ABW", helper);
  workflow.start(argc, argv);

  return 0;
}
