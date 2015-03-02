//! \sbl_add_executable_to_Applications{sbl-bif-chains-atomic.exe, List all water mediated binary interfaces between chains of an input molecular complex, Space_filling_model_interface_finder}

#include "Space_filling_model_interface_finder_traits.hpp"
#include "Space_filling_model_interface_finder_workflow.hpp"
#include <SBL/Models/Chain_label_traits.hpp>
#include <SBL/Models/Default_annotated_atom_traits.hpp>

#include <SBL/Models/Particle_annotator_collector.hpp>
#include <SBL/Models/Radius_annotator_for_particles_with_annotated_name.hpp>
#include <SBL/Models/Name_annotator_for_atoms.hpp>

typedef SBL::Models::Default_annotated_atom_with_epick_traits                           Particle_traits_base;
typedef Particle_traits_base::Default_atoms_builder                                     Particles_builder;
typedef Particle_traits_base::Default_atoms_builder                                     Particles_builder;

typedef SBL::Models::T_Name_annotator_for_atoms<>                                       Name_annotator;
typedef SBL::Models::T_Radius_annotator_for_particles_with_annotated_name  
<Particle_traits_base::FT>                                                              Radius_annotator;
typedef SBL::Models::T_Particle_annotator_collector
<Name_annotator, Radius_annotator>                                                      Annotations_loader;

typedef T_Space_filling_model_interface_finder_traits<Annotations_loader,
						      Particle_traits_base, 
						      Particles_builder,
						      SBL::Models::Chain_label_traits>  Traits;

typedef T_Space_filling_model_interface_finder_workflow<Traits>                         Workflow;


int main(int argc, char *argv[])
{
  Workflow workflow("sbl-bif-chains-atomic", "This application is designed for the atomic level, and each chain is considerated as a partner.");
  workflow.start(argc, argv);

  return 0;
}

