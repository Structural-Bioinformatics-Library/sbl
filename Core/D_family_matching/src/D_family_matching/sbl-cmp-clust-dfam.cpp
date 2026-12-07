//! \sbl_add_program_to_Core{sbl-cmp-clust-dfam.exe, An executable to compute the so called D-family matching to compare two clusterings of the same set, D_family_matching}
#include "D_Family_matching_problem_traits.hpp"
#include "D_Family_matching_problem_workflow.hpp"

typedef T_D_Family_matching_problem_workflow<D_Family_matching_problem_traits>          Workflow;

int main(int argc, char *argv[])
{
  Workflow workflow("sbl-d-family-matching", "Union of trees");
  workflow.start(argc, argv);
  workflow.serialize_solution();
  return 0;
}

