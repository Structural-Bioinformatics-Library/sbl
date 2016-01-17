//! \sbl_add_program_to_Applications{sbl-conf-ensemble-comparison-euclid.exe, Compare two conformational ensemble with different methods , Conformational_ensemble_comparison}

#include "Conformational_ensemble_comparison_traits.hpp"
#include "Conformational_ensemble_comparison_workflow.hpp"
#include<SBL/Models/Geometric_conformation_traits.hpp>


typedef SBL::Models::T_Geometric_conformation_traits<>              Conformation_traits;
typedef Conformation_traits::Conformation                           Sample;
typedef Conformation_traits::Geometric_kernel                       K;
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
