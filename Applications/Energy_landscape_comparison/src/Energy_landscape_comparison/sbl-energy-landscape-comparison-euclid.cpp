//! \sbl_add_program_to_Applications{sbl-cenergy-landscape-comparison-euclid.exe, Compare two transition graphs using eath mover distance algorithms with Euclidean distance metric , Energy_landscape_comparison}

#include "Energy_landscape_comparison_traits.hpp"
#include "Energy_landscape_comparison_workflow.hpp"

#include <CGAL/Cartesian_d.h>

#include <SBL/CSB/Least_RMSD_cartesian.hpp>
#include <SBL/Models/Elevated_sample.hpp>

typedef CGAL::Cartesian_d<double>                                                K;

typedef SBL::Models::T_Elevated_sample<SBL::Models::T_Sample_as_point_d<K::FT> > EL_sample;
class Distance
{
public:
  typedef EL_sample Point;
  typedef K::FT     FT;
  inline FT operator()(const Point& p, const Point& q)const{return CGAL::sqrt((p - q).squared_length());}
};

typedef T_Energy_landscape_comparison_traits<K, EL_sample, Distance>             Traits;
typedef T_Energy_landscape_comparison_workflow<Traits>                           Workflow;


int main(int argc, char *argv[])
{
  Workflow workflow("sbl-energy-landscape-comparison-euclid", "");
  workflow.start(argc, argv);
  return 0;
}
