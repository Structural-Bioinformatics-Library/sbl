//! \sbl_add_program_to_Applications{sbl-conf-ensemble-comparison-lrmsd.exe, Compare two conformational ensemble with different methods , Conformational_ensemble_comparison}

#include "Conformational_ensemble_comparison_traits.hpp"
#include "Conformational_ensemble_comparison_workflow.hpp"
#include <CGAL/Cartesian_d.h>
#include<SBL/CSB/Least_RMSD_cartesian.hpp>
#include<SBL/Models/Sample_as_point_d.hpp>
  
typedef CGAL::Cartesian_d<double> K;
typedef SBL::Models::T_Sample_as_point_d<double>                    Sample;
typedef SBL::CSB::T_Least_RMSD_cartesian_with_chirality<Sample>     Distance;

typedef T_Conformational_ensemble_comparison_traits<K, Distance> Traits;
typedef T_Conformational_ensemble_comparison_workflow<Traits>    Workflow;

int main(int argc, char *argv[])
{
  Workflow workflow("sbl-conf-ensemble-comparison-lrmsd", "");
  workflow.start(argc, argv);
  return 0;
}
