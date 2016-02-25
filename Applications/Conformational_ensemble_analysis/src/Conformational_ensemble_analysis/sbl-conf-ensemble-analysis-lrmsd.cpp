//! \sbl_add_program_to_Applications{sbl-conf-ensemble-analysis-lrmsd.exe, Make analysis over a conformation ensemble embedded in a metric space\, and elevated by adensity function , Conformational_ensemble_analysis}

#include<SBL/CSB/Least_RMSD_cartesian.hpp>
#include<SBL/Models/Geometric_conformation_traits.hpp>

#include "Conformational_ensemble_density_functions.hpp"
#include "Conformational_ensemble_analysis_traits.hpp"
#include "Conformational_ensemble_analysis_workflow.hpp"


typedef SBL::Models::T_Geometric_conformation_traits<>              Conformation_traits;
typedef Conformation_traits::Conformation                           Sample;
typedef Conformation_traits::Geometric_kernel                       K;
typedef SBL::CSB::T_Least_RMSD_cartesian_with_chirality<Sample>     Distance;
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
  Workflow workflow("sbl-conf-ensemble-analysis-lrmsd", "This program uses the lRMSD.");
  workflow.start(argc, argv);
  workflow.dump_xml_summary();
  return 0;
}
