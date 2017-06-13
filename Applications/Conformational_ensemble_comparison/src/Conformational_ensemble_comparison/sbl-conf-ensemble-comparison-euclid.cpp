//! \sbl_add_program_to_Applications{sbl-conf-ensemble-comparison-euclid.exe, Compare two conformational ensemble with different methods , Conformational_ensemble_comparison}

#include "Conformational_ensemble_comparison_traits.hpp"
#include "Conformational_ensemble_comparison_workflow.hpp"

typedef std::vector<double> Conformation;
typedef SBL::Models::T_Conformation_traits<Conformation>              Conformation_traits;
typedef CGAL::Cartesian_d<double> K;
class Distance
{
public:
  typedef K::FT FT;
  typedef Conformation Point;
  inline FT operator()(const Point& p, const Point& q)const
  {
    FT d = 0;
    for(std::size_t i = 0; i < Conformation_traits::dimension(p); i++)
      d += (Conformation_traits::at(p, i) - Conformation_traits::at(q, i))*(Conformation_traits::at(p, i) - Conformation_traits::at(q, i));
    return CGAL::sqrt(d);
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
