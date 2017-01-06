#include "D_Family_matching_problem_traits.hpp"
#include "D_Family_matching_problem_workflow.hpp"
#include "Spanning_tree_generators.hpp"

typedef T_D_Family_matching_problem_workflow<D_Family_matching_problem_traits>          Workflow;


int main(int argc, char *argv[])
{
  Workflow workflow("sbl-kd-matching", "Union of paths");
  workflow.start(argc, argv);
  workflow.serialize_solution();
  return 0;
}

