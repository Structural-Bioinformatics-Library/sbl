//! \sbl_add_executable_to_Applications{sbl-vorshell-bp-IGAgW-atomic.exe, Compute the Atom Shelling Trees of atoms at a IG-Ag molecular interface, Space_filling_model_shelling_diagram_surface_encoding}

#include <SBL/Models/Atom_with_flat_info_and_annotations_traits.hpp>
#include <SBL/Models/IGAg_label_traits.hpp>
#include <SBL/Models/Water_label_traits.hpp>

#include "Space_filling_model_shelling_diagram_surface_encoding_traits.hpp"
#include "Space_filling_model_shelling_diagram_surface_encoding_workflow.hpp"

typedef SBL::Models::Atom_with_flat_info_and_annotations_traits_epick              Particle_traits_base;
typedef SBL::Models::IGAg_label_traits                                     Partner_labels_traits;
typedef SBL::Models::Water_label_traits                                    Mediator_labels_traits;
typedef Particle_traits_base::Annotator_default                            Particle_annotator;
typedef Particle_traits_base::Atom_with_flat_infos_builder                        Particles_builder;

typedef T_Space_filling_model_shelling_diagram_surface_encoding_traits<Particle_traits_base,
								       Partner_labels_traits,
								       Mediator_labels_traits,
								       Particle_annotator,
								       Particles_builder>      Traits;
typedef T_Space_filling_model_shelling_diagram_surface_encoding_workflow<Traits>               Workflow;

int main(int argc, char *argv[])
{
  std::string helper = "Not done.";
  Workflow workflow("sbl-vorshell-bp-IGAgW-atomic", helper);
  workflow.start(argc, argv);

  return 0;
}

