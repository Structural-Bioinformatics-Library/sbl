//! \sbl_add_executable_to_Applications{sbl-pdb-trimmer.exe, Output a PDB file with selected atoms, Space_filling_model_PDB_trimmer}

#include <SBL/Models/Default_annotated_atom_traits.hpp>
#include <SBL/Models/AB_label_traits.hpp>
#include <SBL/Models/Water_label_traits.hpp>

#include <SBL/Models/Particle_annotator_collector.hpp>
#include <SBL/Models/Radius_annotator_for_particles_with_annotated_name.hpp>
#include <SBL/Models/Name_annotator_for_atoms.hpp>

#include "Space_filling_model_PDB_trimmer_traits.hpp"
#include "Space_filling_model_PDB_trimmer_workflow.hpp"



typedef SBL::Models::Default_annotated_atom_with_epick_traits              Particle_traits_base;
typedef SBL::Models::AB_label_traits                                       Partner_labels_traits;
typedef SBL::Models::Water_label_traits                                    Mediator_labels_traits;
typedef Particle_traits_base::Default_atoms_builder                        Particles_builder;

typedef Particle_traits_base::Annotator_default                            Annotations_loader;

typedef T_Space_filling_model_PDB_trimmer_traits<Annotations_loader,
						 Particle_traits_base,
						 Particles_builder,
						 Partner_labels_traits,
						 Mediator_labels_traits>      Traits;


typedef T_Space_filling_model_PDB_trimmer_workflow<Traits>                    Workflow;

int main(int argc, char *argv[])
{
  Workflow workflow("sbl-intervor-ABW-atomic", "");
  workflow.start(argc, argv);

  return 0;
}
