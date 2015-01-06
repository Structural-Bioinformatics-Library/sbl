#include "Conformational_ensemble_analysis_traits.hpp"
#include "Conformational_ensemble_analysis_workflow.hpp"


typedef T_Conformational_ensemble_analysis_traits<Annotations_loader,
					       Particle_traits_base,
					       Particles_builder,
					       Partner_labels_traits,
					       Mediator_labels_traits>      Traits;


typedef T_Conformational_ensemble_analysis_workflow<Traits>                    Workflow;

int main(int argc, char *argv[])
{
  Workflow workflow("sbl-conf-ensemble-analysis", "");
  workflow.start(argc, argv);
  workflow.dump_xml_summary();
  return 0;
}
