//! \addExecutableToApplications{sbl-vorshell-bp-IGAgW-fine-grained-atomic-outside-interface.exe, Compute the Atom Shelling Trees of atoms at a IG-Ag molecular interface with hierarchical decomposition, Space_filling_model_shelling_diagram_surface_encoding}

// #include <SBL/Models/Default_annotated_atom_traits.hpp>
#include "Annotated_atom_with_epick_trait_with_solvation_parameter.hpp"
#include <SBL/Models/IGAg_fine_grained_label_traits.hpp>
#include <SBL/Models/Water_label_traits.hpp>

#include <SBL/Models/Particle_annotator_collector.hpp>
#include <SBL/Models/Radius_annotator_for_particles_with_annotated_name.hpp>
#include <SBL/Models/Name_annotator_for_atoms.hpp>
#include "Solvation_parameter_annotator_for_atoms.hpp"

#include "Space_filling_model_shelling_diagram_surface_encoding_traits_extra_stats.hpp"
#include "Space_filling_model_shelling_diagram_surface_encoding_workflow_extra_stats.hpp"

// typedef SBL::Models::Default_annotated_atom_with_epick_traits              Particle_traits_base;
typedef SBL::Models::Annotated_atom_with_epick_traits_with_solvation_parameter           Particle_traits_base;
typedef SBL::Models::IGAg_fine_grained_label_traits                        Partner_labels_traits;
typedef SBL::Models::Water_label_traits                                    Mediator_labels_traits;
typedef Particle_traits_base::Default_atoms_builder                        Particles_builder;

typedef SBL::Models::T_Name_annotator_for_atoms<>                          Name_annotator;
typedef SBL::Models::T_Radius_annotator_for_particles_with_annotated_name
<Particle_traits_base::FT>                                                 Radius_annotator;
typedef SBL::Models::T_Solvation_parameter_annotator_for_atoms<>             Solvation_parameter_annotator;
typedef SBL::Models::T_Particle_annotator_collector
<Name_annotator, Radius_annotator>          Annotations_loader_base;

typedef SBL::Models::T_Particle_annotator_collector
<Solvation_parameter_annotator, Annotations_loader_base>          Annotations_loader;

// first template parameter: a patch consists in all atoms (not only at interface)
typedef T_Space_filling_model_shelling_diagram_surface_encoding_traits_extra_stats<false,
										   Annotations_loader,
										   Particle_traits_base,
										   Particles_builder,
										   Partner_labels_traits,
										   Mediator_labels_traits>      Traits;

typedef T_Space_filling_model_shelling_diagram_surface_encoding_workflow_extra_stats<Traits>                Workflow;

int main(int argc, char *argv[])
{
  std::string helper = "Not done.";
  Workflow workflow("sbl-vorshell-bp-IGAgW-fine-grained-atomic-outside-interface", helper);
  workflow.start(argc, argv);

  return 0;
}
