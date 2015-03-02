//! \sbl_add_executable_to_Applications{sbl-intervor-IGAgW-coarse-grain-one-per-residue.exe, Provide statistics on a coarse grained water mediated IG-Ag molecular interface (1 particle per residue), Space_filling_model_interface}


#include <SBL/Models/Coarse_annotated_atom_traits.hpp>
#include <SBL/Models/IGAg_label_traits.hpp>
#include <SBL/Models/Water_label_traits.hpp>

#include <SBL/Models/Particle_annotator_collector.hpp>
#include <SBL/Models/Radius_annotator_for_particles_with_annotated_name.hpp>
#include <SBL/Models/Name_annotator_for_pseudo_atoms.hpp>

#include "Space_filling_model_interface_traits.hpp"
#include "Space_filling_model_interface_workflow.hpp"

typedef SBL::Models::Coarse_annotated_atom_with_epick_traits               Particle_traits_base;
typedef SBL::Models::IGAg_label_traits                                     Partner_labels_traits;
typedef SBL::Models::Water_label_traits                                    Mediator_labels_traits;
typedef Particle_traits_base::Coarse_atoms_one_barycenter_builder          Particles_builder;

typedef SBL::Models::T_Name_annotator_for_pseudo_atoms<>                   Name_annotator;
typedef SBL::Models::T_Radius_annotator_for_particles_with_annotated_name
<Particle_traits_base::FT>                                                 Radius_annotator;
typedef SBL::Models::T_Particle_annotator_collector
<Name_annotator, Radius_annotator>                                         Annotations_loader;

typedef T_Space_filling_model_interface_traits<Annotations_loader,
					       Particle_traits_base,
					       Particles_builder,
					       Partner_labels_traits,
					       Mediator_labels_traits>      Traits;


typedef T_Space_filling_model_interface_workflow<Traits>                    Workflow;

int main(int argc, char *argv[])
{
  Workflow workflow("sbl-intervor-IGAgW-coarse-grain-one-per-residue", "");
  workflow.start(argc, argv);

  return 0;
}
