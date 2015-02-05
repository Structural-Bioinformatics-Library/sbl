#include "Energy_landscape_comparison_traits.hpp"
#include "Energy_landscape_comparison_workflow.hpp"

#include <CGAL/Cartesian_d.h>

typedef CGAL::Cartesian_d<double> K;

typedef T_Energy_landscape_comparison_traits<K>        Traits;
typedef T_Energy_landscape_comparison_workflow<Traits> Workflow;


int main(int argc, char *argv[])
{
  Workflow workflow("sbl-energy-landscape-comparison", "");
  workflow.start(argc, argv);
  return 0;
}
