//! \sbl_add_program_to_Applications{sbl-conf-ensemble-analysis-euclid.exe, Make analysis over a conformation ensemble embedded in a metric space\, and elevated by a density function , Conformational_ensemble_analysis}

#include<CGAL/Cartesian_d.h>
#include<SBL/CSB/Least_RMSD_cartesian.hpp>
#include<SBL/Models/Sample_as_point_d.hpp>

#include "Conformational_ensemble_density_functions.hpp"
#include "Conformational_ensemble_analysis_traits.hpp"
#include "Conformational_ensemble_analysis_workflow.hpp"


typedef CGAL::Cartesian_d<double>                                   K;
typedef SBL::Models::T_Sample_as_point_d<double>                    Sample;
class Distance
{
public:
  typedef Sample Point;
  typedef K::FT  FT;
  inline FT operator()(const Point& p, const Point& q)const {return CGAL::sqrt((p - q).squared_length());}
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
  Workflow workflow("sbl-conf-ensemble-analysis-euclid", "This program uses an Euclidean distance.");
  workflow.start(argc, argv);
  workflow.dump_xml_summary();
  return 0;
}
