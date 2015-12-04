//! \sbl_add_program_to_Applications{sbl-conf-ensemble-comparison-euclid.exe, Compare two conformational ensemble with different methods , Conformational_ensemble_comparison}

#include "Conformational_ensemble_comparison_traits.hpp"
#include "Conformational_ensemble_comparison_workflow.hpp"
#include <CGAL/Cartesian_d.h>
#include<SBL/Models/Sample_as_point_d.hpp>

typedef CGAL::Cartesian_d<double> K;
typedef SBL::Models::T_Sample_as_point_d<double>                    Sample;
class Distance
{
public:
  typedef K::FT FT;
  typedef Sample Point;
  inline FT operator()(const Point& p, const Point& q)const
  {
    return CGAL::sqrt((p - q).squared_length());
  }
};

typedef T_Conformational_ensemble_comparison_traits<K, Distance> Traits;
typedef T_Conformational_ensemble_comparison_workflow<Traits>    Workflow;

int main(int argc, char *argv[])
{
  Workflow workflow("sbl-conf-ensemble-comparison-euclid", "This program is designed for Euclidean distance");
  workflow.start(argc, argv);
  return 0;
}
