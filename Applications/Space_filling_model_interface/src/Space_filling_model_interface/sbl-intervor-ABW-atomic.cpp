//! \sbl_add_program_to_Applications{sbl-intervor-ABW-atomic.exe, Provide statistics on an atomic water mediated binary molecular interface, Space_filling_model_interface}

#include <SBL/Models/Atom_with_flat_info_and_annotations_traits.hpp>
#include <SBL/Models/AB_label_traits.hpp>
#include <SBL/Models/Water_label_traits.hpp>

#include <SBL/CSB/Buried_surface_area_particle_visitor.hpp>

#include "Space_filling_model_interface_traits.hpp"
#include "Space_filling_model_interface_workflow.hpp"



typedef SBL::Models::T_Atom_with_flat_info_and_annotations_traits<>        Particle_traits_base;
typedef SBL::Models::AB_label_traits                                       Partner_labels_traits;
typedef SBL::Models::Water_label_traits                                    Mediator_labels_traits;
typedef Particle_traits_base::Annotator_default                            Particle_annotator;
typedef Particle_traits_base::Atom_with_flat_infos_builder                 Particles_builder;

typedef SBL::CSB::T_BSA_record_atomic<Partner_labels_traits,Particle_traits_base::Particle_type> Particle_BSA_record;

typedef T_Space_filling_model_interface_traits<Particle_traits_base,
					       Partner_labels_traits,
					       Mediator_labels_traits,
					       Particle_annotator,
					       Particles_builder,
					       Particle_BSA_record>           Traits;
typedef T_Space_filling_model_interface_workflow<Traits>                    Workflow;

int main(int argc, char *argv[])
{
  Workflow workflow("sbl-intervor-ABW-atomic", "");
  workflow.start(argc, argv);

  return 0;
}
