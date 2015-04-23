//! \sbl_add_executable_to_Applications{sbl-intervor-ABW-coarse-grain-two-per-residue.exe, Provide statistics on a coarse grained water mediated binary molecular interface (2 particles per residue), Space_filling_model_interface}

#include <SBL/Models/Coarse_annotated_atom_traits.hpp>
#include <SBL/Models/AB_label_traits.hpp>
#include <SBL/Models/Water_label_traits.hpp>

#include "Space_filling_model_interface_traits.hpp"
#include "Space_filling_model_interface_workflow.hpp"

typedef SBL::Models::Coarse_annotated_atom_with_epick_traits               Particle_traits_base;
typedef SBL::Models::AB_label_traits                                       Partner_labels_traits;
typedef SBL::Models::Water_label_traits                                    Mediator_labels_traits;
typedef Particle_traits_base::Coarse_atoms_two_barycenters_builder         Particles_builder;
typedef Particle_traits_base::Annotator_default                            Particle_annotator;

typedef T_Space_filling_model_interface_traits<Particle_traits_base,
					       Partner_labels_traits,
					       Mediator_labels_traits,
					       Particle_annotator,
					       Particles_builder>           Traits;
typedef T_Space_filling_model_interface_workflow<Traits>                    Workflow;

int main(int argc, char *argv[])
{
  Workflow workflow("sbl-intervor-ABW-coarse-grain-two-per-residue", "");
  workflow.start(argc, argv);

  return 0;
}
