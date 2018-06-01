//! \sbl_add_program_to_Applications{sbl-Morse-theory-based-analyzer-vwg.exe, Computes the watershed transform of an ensemble of d-dimensional points embedded in a vertex weighted graph, Morse_Smale_Witten_chain_complex}

#include "Morse_theory_based_analyzer_for_vertex_weighted_graph_traits.hpp"
#include "Morse_theory_based_analyzer_for_vertex_weighted_graph_workflow.hpp"

typedef T_Morse_theory_based_analyzer_for_vertex_weighted_graph_traits<double, true>  Traits;
// typedef T_Morse_theory_based_analyzer_for_vertex_weighted_graph_traits<double>  Traits;
typedef T_Morse_theory_based_analyzer_for_vertex_weighted_graph_workflow<Traits>       Workflow;

int main(int argc, char *argv[])
{
  Workflow workflow("sbl-Morse-theory-based-analyzer-vwg", "This application is designed for euclidean distance.");
  workflow.start(argc, argv);
  return 0;
}

