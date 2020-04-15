//! \sbl_add_program_to_Applications{sbl-comodo-domainsW-atomic.exe, Analyze the correlation between identical domains of two conformations of the same protein\, or homologous domains of two different proteins, Correlated_motions_by_domain}

#include "Correlated_motions_by_domain_traits.hpp"
#include "Correlated_motions_by_domain_workflow.hpp"
#include <SBL/Models/Atom_with_flat_info_and_annotations_traits.hpp>
#include <SBL/Models/Domain_label_traits.hpp>

typedef SBL::Models::T_Atom_with_flat_info_and_annotations_traits<>                    Particle_traits_base;
typedef SBL::Models::Domain_label_traits                                               Partner_labels_traits;
typedef Particle_traits_base::Atom_with_flat_infos_builder                             Particles_builder;
typedef Particle_traits_base::Annotator_default                                        Particle_annotator;

typedef T_Correlated_motions_by_domain_traits<Particle_traits_base, 
					      Partner_labels_traits,
					      Particle_annotator,
					      Particles_builder>                       Traits;
typedef T_Correlated_motions_by_domain_workflow<Traits>                                Workflow;


int main(int argc, char *argv[])
{
  Workflow workflow("sbl-comodo-domainsW-atomic", "This application is designed for the atomic level and each domain is considerated as a primitive label.");
  workflow.start(argc, argv);

  return 0;
}

