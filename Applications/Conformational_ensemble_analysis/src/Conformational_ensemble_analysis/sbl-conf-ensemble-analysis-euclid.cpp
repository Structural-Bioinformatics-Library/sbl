//! \sbl_add_program_to_Applications{sbl-conf-ensemble-analysis-euclid.exe, Make analysis over a conformation ensemble embedded in a metric space\, and elevated by adensity function , Conformational_ensemble_analysis}

#include "Conformational_ensemble_density_functions.hpp"
#include "Conformational_ensemble_analysis_traits.hpp"
#include "Conformational_ensemble_analysis_workflow.hpp"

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
// template <class Graph>
// struct T_Density_function : public T_Morse_function_for_elevated_NNG<Graph, K::FT, true> {};
// template <class Graph>
// struct T_Density_function : public T_Morse_function_for_NNG_density_from_neighbors<Graph, K::FT, true> {};
// template <class Graph>
// struct T_Density_function : public T_Morse_function_for_NNG_density_from_distance_to_neighbors<Graph, K::FT, true> {};
template <class Graph>
struct T_Density_function : public T_Morse_function_for_NNG_density_from_inverse_distance_to_neighbors<Graph, K::FT, true> {};
// template <class Graph>
// struct T_Density_function : public T_Morse_function_for_NNG_density_from_gaussians<Graph, K::FT, true> {};

typedef T_Conformational_ensemble_analysis_traits<K, Distance, T_Density_function> Traits;
typedef T_Conformational_ensemble_analysis_workflow<Traits>                        Workflow;

int main(int argc, char *argv[])
{
  Workflow workflow("sbl-conf-ensemble-analysis-euclid", "This program uses the Euclidean distance.");
  workflow.start(argc, argv);
  workflow.dump_xml_summary();
  return 0;
}
