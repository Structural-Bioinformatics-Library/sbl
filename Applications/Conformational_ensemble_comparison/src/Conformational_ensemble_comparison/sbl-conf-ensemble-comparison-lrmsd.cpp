//! \sbl_add_program_to_Applications{sbl-conf-ensemble-comparison-lrmsd.exe, Compare two conformational ensemble with different methods , Conformational_ensemble_comparison}

#include "Conformational_ensemble_comparison_traits.hpp"
#include "Conformational_ensemble_comparison_workflow.hpp"
#include<SBL/CSB/Least_RMSD_cartesian.hpp>
#include<SBL/Models/Geometric_conformation_traits.hpp>

typedef SBL::Models::T_Geometric_conformation_traits<>              Conformation_traits;
typedef Conformation_traits::Conformation                           Sample;
typedef Conformation_traits::Geometric_kernel                       K;
typedef SBL::CSB::T_Least_RMSD_cartesian_with_chirality<Sample>     Distance;

typedef T_Conformational_ensemble_comparison_traits<K, Distance> Traits;
typedef T_Conformational_ensemble_comparison_workflow<Traits>    Workflow;

int main(int argc, char *argv[])
{
  Workflow workflow("sbl-conf-ensemble-comparison-lrmsd", "");
  workflow.start(argc, argv);
  return 0;
}
