#include "Transition_graph_builder_from_sampled_energy_landscape_traits.hpp"
#include "Transition_graph_builder_from_sampled_energy_landscape_workflow.hpp"

#include <CGAL/Cartesian_d.h>
#include <SBL/CSB/Least_RMSD_cartesian.hpp>
#include "Conformational_ensemble_density_functions.hpp"

typedef CGAL::Cartesian_d<double>                                   K;
typedef SBL::CSB::T_Least_RMSD_cartesian_with_chirality<K::Point_d> Distance;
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

typedef T_Transition_graph_builder_from_sampled_energy_landscape_traits<K, Distance, T_Density_function> Traits;
typedef T_Transition_graph_builder_from_sampled_energy_landscape_workflow<Traits>                        Workflow;

int main(int argc, char *argv[])
{
  Workflow workflow("sbl-transition-graph-builder-from-sampled-energy-landscape-lrmsd", " This application is designed for lRMSD distance.");
  workflow.start(argc, argv);
  workflow.save_transition_graph();
  return 0;
}
