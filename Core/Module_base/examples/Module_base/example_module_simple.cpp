//Code for the workflow
#include <SBL/Modules/Module_based_workflow.hpp>

//Code for the module
#include "Factorial_module.hpp"

//Alias fot the workflow class name
typedef SBL::Modules::Module_based_workflow Workflow;

//Run the application
int main(int argc, char *argv[])
{
  //Create an empty workflow
  Workflow workflow("optional-application-name");

  //Add the factorial module to the workflow
  Workflow::Vertex u = workflow.register_module<Factorial_module>("Optional Module Name");

  //Attach the factorial module to the Start vertex.
  workflow.set_start_module(u);

  //Attach the factorial module to the End vertex.
  workflow.set_end_module(u);

  //Parse the command line options and store them, if any.
  workflow.parse_command_line(argc, argv);

  //Run the workflow from the Start vertex.
  workflow.start();

  return 0;
}
