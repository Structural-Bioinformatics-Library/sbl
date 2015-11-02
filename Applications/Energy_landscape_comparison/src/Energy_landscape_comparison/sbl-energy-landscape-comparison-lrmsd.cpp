//! \sbl_add_program_to_Applications{sbl-cenergy-landscape-comparison-lrmsd.exe, Compare two transition graphs using eath mover distance algorithms with lRMSD metric , Energy_landscape_comparison}

#include "Energy_landscape_comparison_traits.hpp"
#include "Energy_landscape_comparison_workflow.hpp"

#include <CGAL/Cartesian_d.h>

#include <SBL/CSB/Least_RMSD_cartesian.hpp>
#include <SBL/Models/Elevated_sample.hpp>

typedef CGAL::Cartesian_d<double>                                                K;

typedef SBL::Models::T_Elevated_sample<SBL::Models::T_Sample_as_point_d<K::FT> > EL_sample;
typedef SBL::CSB::T_Least_RMSD_cartesian_with_chirality<EL_sample>               Distance;

typedef T_Energy_landscape_comparison_traits<K, EL_sample, Distance>             Traits;
typedef T_Energy_landscape_comparison_workflow<Traits>                           Workflow;


int main(int argc, char *argv[])
{
  Workflow workflow("sbl-energy-landscape-comparison-lrmsd", "");
  workflow.start(argc, argv);
  return 0;
}
