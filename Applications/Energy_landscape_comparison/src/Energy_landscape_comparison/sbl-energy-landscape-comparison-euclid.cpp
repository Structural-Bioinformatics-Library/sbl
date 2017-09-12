//! \sbl_add_program_to_Applications{sbl-cenergy-landscape-comparison-euclid.exe, Compare two transition graphs using eath mover distance algorithms with Euclidean distance metric , Energy_landscape_comparison}

#include "Energy_landscape_comparison_traits.hpp"
#include "Energy_landscape_comparison_workflow.hpp"

#include <SBL/Models/Conformation_traits_vector.hpp>
#include <SBL/Models/Conformation_traits_with_height.hpp>
#include <CGAL/Cartesian_d.h>

typedef std::vector<double> EL_sample_base;
typedef SBL::Models::T_Conformation_with_height<EL_sample_base, double> EL_sample;
typedef SBL::Models::T_Conformation_traits<EL_sample>              Conformation_traits;
typedef CGAL::Cartesian_d<double> K;

class Distance
{
public:
  typedef EL_sample Point;
  typedef K::FT     FT;
  inline FT operator()(const Point& p, const Point& q)const
  {
    FT d = 0;
    for(std::size_t i = 0; i < Conformation_traits::dimension(p); i++)
      d += (Conformation_traits::at(p, i) - Conformation_traits::at(q, i))*(Conformation_traits::at(p, i) - Conformation_traits::at(q, i));
    return CGAL::sqrt(d);
  }
};

typedef T_Energy_landscape_comparison_traits<K, EL_sample, Distance>             Traits;
typedef T_Energy_landscape_comparison_workflow<Traits>                           Workflow;


int main(int argc, char *argv[])
{
  Workflow workflow("sbl-energy-landscape-comparison-euclid", "");
  workflow.start(argc, argv);
  return 0;
}
