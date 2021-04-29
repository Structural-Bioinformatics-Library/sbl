//! \sbl_add_program_to_Applications{sbl-intervor-IGAgW-coarse-grain-one-per-residue.exe, Provide statistics on a coarse grained water mediated IG-Ag molecular interface (2 particles per residue), Space_filling_model_interface}

#include <SBL/Models/Pseudo_atom_per_residue_spec_with_flat_info_and_annotations_traits.hpp>
#include <SBL/Models/IGAg_label_traits.hpp>
#include <SBL/Models/Water_label_traits.hpp>

#include <SBL/CSB/Buried_surface_area_particle_visitor.hpp>

#include "Space_filling_model_interface_traits.hpp"
#include "Space_filling_model_interface_workflow.hpp"

typedef SBL::Models::T_Pseudo_atom_per_residue_spec_with_flat_info_and_annotations_traits<>        Particle_traits_base;
typedef SBL::Models::IGAg_label_traits                                                             Partner_labels_traits;
typedef SBL::Models::Water_label_traits                                                            Mediator_labels_traits;
typedef Particle_traits_base::Annotator_default                                                    Particle_annotator;
typedef Particle_traits_base::Pseudo_atom_per_residue_spec_with_flat_infos_two_barycenters_builder Particles_builder;

typedef SBL::CSB::T_BSA_record_pseudoatom<Partner_labels_traits,Particle_traits_base::Particle_type> Particle_BSA_record;

typedef T_Space_filling_model_interface_traits<Particle_traits_base,
					       Partner_labels_traits,
					       Mediator_labels_traits,
					       Particle_annotator,
					       Particles_builder,
					       Particle_BSA_record>           Traits;
typedef T_Space_filling_model_interface_workflow<Traits>                    Workflow;

int main(int argc, char *argv[])
{
  Workflow workflow("sbl-intervor-IGAgW-coarse-grain-two-per-residue", "");
  workflow.start(argc, argv);

  return 0;
}
