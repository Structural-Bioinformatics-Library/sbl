#include "Energy_landscape_analysis_traits.hpp"
#include "Energy_landscape_analysis_workflow.hpp"

#include <CGAL/Cartesian_d.h>

typedef CGAL::Cartesian_d<double> K;

typedef T_Energy_landscape_analysis_traits<K>        Traits;
typedef T_Energy_landscape_analysis_workflow<Traits> Workflow;


int main(int argc, char *argv[])
{
  Workflow workflow("sbl-energy-landscape-analysis", "");
  workflow.start(argc, argv);
  workflow.save_new_transition_graph();
  return 0;
}
