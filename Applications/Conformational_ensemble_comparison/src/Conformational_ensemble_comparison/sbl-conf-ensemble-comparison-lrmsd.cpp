//! \sbl_add_program_to_Applications{sbl-conf-ensemble-comparison-lrmsd.exe, Compare two conformational ensemble with different methods , Conformational_ensemble_comparison}

#include "Conformational_ensemble_comparison_traits.hpp"
#include "Conformational_ensemble_comparison_workflow.hpp"
#include<SBL/CSB/Least_RMSD_cartesian.hpp>

typedef std::vector<double> Conformation;
typedef SBL::Models::T_Conformation_traits<Conformation>              Conformation_traits;
typedef CGAL::Cartesian_d<double> K;
typedef SBL::CSB::T_Least_RMSD_cartesian_with_chirality<Conformation>     Distance;

typedef T_Conformational_ensemble_comparison_traits<K, Distance> Traits;
typedef T_Conformational_ensemble_comparison_workflow<Traits>    Workflow;

int main(int argc, char *argv[])
{
  Workflow workflow("sbl-conf-ensemble-comparison-lrmsd", "");
  workflow.start(argc, argv);
  return 0;
}
