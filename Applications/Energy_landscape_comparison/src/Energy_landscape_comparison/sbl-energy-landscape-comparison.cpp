//! \sbl_add_program_to_Applications{sbl-cenergy-landscape-comparison.exe, Compare two transition graphs using eath mover distance algorithms , Energy_landscape_comparison}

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
