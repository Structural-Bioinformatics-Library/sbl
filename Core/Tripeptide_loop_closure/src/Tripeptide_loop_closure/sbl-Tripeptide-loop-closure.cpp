#include "Workflow_for_Tripeptide_loop_closure.hpp"
int main(int argc, char *argv[])
{
  Workflow_for_Tripeptide_loop_closure workflow;
  workflow.parse_command_line(argc, argv);
  workflow.set_loader_options(argc, argv);
  workflow.load();
  workflow.initialize();
  workflow.start();
  return 0;
}

