//! \sbl_add_program_to_Applications{sbl-cenergy-landscape-comparison-lrmsd.exe, Compare two transition graphs using eath mover distance algorithms with lRMSD metric , Energy_landscape_comparison}

#include "Energy_landscape_comparison_traits.hpp"
#include "Energy_landscape_comparison_workflow.hpp"

#include <SBL/CSB/Least_RMSD_cartesian.hpp>
#include <SBL/Models/Conformation_with_height_traits.hpp>

typedef SBL::Models::T_Conformation_with_height_traits<> Conformation_traits;
typedef Conformation_traits::Conformation                EL_sample;
typedef Conformation_traits::Geometric_kernel            K;
typedef SBL::CSB::T_Least_RMSD_cartesian_with_chirality<EL_sample>               Distance;

typedef T_Energy_landscape_comparison_traits<K, EL_sample, Distance>             Traits;
typedef T_Energy_landscape_comparison_workflow<Traits>                           Workflow;


int main(int argc, char *argv[])
{
  Workflow workflow("sbl-energy-landscape-comparison-lrmsd", "");
  workflow.start(argc, argv);
  return 0;
}
