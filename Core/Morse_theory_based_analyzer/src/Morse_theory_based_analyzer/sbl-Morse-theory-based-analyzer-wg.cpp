//! \sbl_add_program_to_Applications{sbl-Morse-theory-based-analyzer-wg.exe, Computes the watershed transform of an ensemble of d-dimensional points embedded in an edge weighted graph, Morse_Smale_Witten_chain_complex}

#include "Morse_theory_based_analyzer_for_weighted_graph_traits.hpp"
#include "Morse_theory_based_analyzer_for_weighted_graph_workflow.hpp"

typedef T_Morse_theory_based_analyzer_for_weighted_graph_traits<double, false>  Traits;
typedef T_Morse_theory_based_analyzer_for_weighted_graph_workflow<Traits>       Workflow;

int main(int argc, char *argv[])
{
  Workflow workflow("sbl-Morse-theory-based-analyzer-wg", "This application is designed for euclidean distance.");
  workflow.start(argc, argv);
  return 0;
}

