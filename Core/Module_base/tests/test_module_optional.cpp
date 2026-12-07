#include <SBL/Modules/Module_based_workflow.hpp>
#include "Factorial_module.hpp"
#include "Combinatorial_module.hpp"

//Alias fot the workflow class name
typedef SBL::Modules::Module_based_workflow Workflow;

// Main
//i===============================================================================
int main(int argc, char *argv[])
{

  Workflow workflow("optional");

  Workflow::Vertex v = workflow.register_module<Factorial_module>("Factorial");
  Workflow::Vertex w = workflow.register_module<Combinatorial_module>("Combinatorial");
  workflow.set_start_module(v);
  workflow.set_start_module(w);
  workflow.set_end_module(v);
  workflow.set_end_module(w);

  workflow.make_optional_module(v, "factorial", "Compute the factorial on an input number");
  workflow.make_optional_module(w, "combinatorial", "Compute the combinatorial of tao input numbers");


  workflow.parse_command_line(argc, argv);
  workflow.start();

  return 0;
}

