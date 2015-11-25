//! \sbl_add_program_to_Applications{sbl-conf-ensemble-comparison-lrmsd.exe, Compare two conformational ensemble with different methods , Conformational_ensemble_comparison}

#include "Conformational_ensemble_comparison_traits.hpp"
#include "Conformational_ensemble_comparison_workflow.hpp"
#include <CGAL/Cartesian_d.h>

typedef CGAL::Cartesian_d<double> K;

typedef T_Conformational_ensemble_comparison_traits<K>        Traits;
typedef T_Conformational_ensemble_comparison_workflow<Traits> Workflow;

int main(int argc, char *argv[])
{
  Workflow workflow("sbl-conf-ensemble-comparison-lrmsd", "");
  workflow.start(argc, argv);
  return 0;
}
