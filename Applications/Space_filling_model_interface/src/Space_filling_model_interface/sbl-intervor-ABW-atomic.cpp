//! \sbl_add_executable_to_Applications{sbl-intervor-ABW-atomic.exe, Provide statistics on an atomic water mediated binary molecular interface, Space_filling_model_interface}

#include <boost/serialization/list.hpp>
#include <SBL/Models/Default_annotated_atom_traits.hpp>
#include <SBL/Models/AB_label_traits.hpp>
#include <SBL/Models/Water_label_traits.hpp>

#include <SBL/Models/Particle_annotator_collector.hpp>
#include <SBL/Models/Radius_annotator_for_particles_with_annotated_name.hpp>
#include <SBL/Models/Name_annotator_for_atoms.hpp>

#include <SBL/Models/Dynamic_annotator_for_atoms.hpp>

#include "Space_filling_model_interface_traits.hpp"
#include "Space_filling_model_interface_workflow.hpp"


typedef SBL::Models::T_Dynamic_annotator_for_atoms<>                       Dynamic_annotator;

typedef SBL::Models::T_Default_annotated_atom_with_epick_traits<std::list<Dynamic_annotator::Dynamic_annotation> >  Particle_traits_base;
//typedef SBL::Models::Default_annotated_atom_with_epick_traits  Particle_traits_base;
typedef SBL::Models::AB_label_traits                                       Partner_labels_traits;
typedef SBL::Models::Water_label_traits                                    Mediator_labels_traits;
typedef Particle_traits_base::Default_atoms_builder                        Particles_builder;

typedef SBL::Models::T_Name_annotator_for_atoms<>                          Name_annotator;
typedef SBL::Models::T_Radius_annotator_for_particles_with_annotated_name
<Particle_traits_base::FT>                                                 Radius_annotator;

// typedef SBL::Models::T_Particle_annotator_collector
// <Name_annotator, Radius_annotator>                                         Annotations_loader;

typedef SBL::Models::T_Dynamic_annotator_for_atoms<>                       Dynamic_annotator;
typedef SBL::Models::T_Particle_annotator_collector
<Name_annotator, Radius_annotator>                                         Annotations_loader_base;
typedef SBL::Models::T_Particle_annotator_collector
<Annotations_loader_base, Dynamic_annotator>                               Annotations_loader;

typedef T_Space_filling_model_interface_traits<Annotations_loader,
					       Particle_traits_base,
					       Particles_builder,
					       Partner_labels_traits,
					       Mediator_labels_traits>      Traits;


typedef T_Space_filling_model_interface_workflow<Traits>                    Workflow;

int main(int argc, char *argv[])
{
  Workflow workflow("sbl-intervor-ABW-atomic", "");
  workflow.start(argc, argv);

  return 0;
}
