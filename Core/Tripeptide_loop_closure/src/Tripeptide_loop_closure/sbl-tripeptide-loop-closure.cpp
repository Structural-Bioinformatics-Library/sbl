//#include "Workflow_for_tripeptide_loop_closure.hpp"
#include "TLC_engine.hpp"

int main(int argc, char *argv[])
{
  // Workflow_for_Tripeptide_loop_closure workflow;
  // workflow.parse_command_line(argc, argv);
  // workflow.set_loader_options(argc, argv);
  // workflow.load();
  // workflow.initialize();
  // workflow.start();

  Tripeptide_loop_closure_engine eng;

  std::ostream* out = &std::cout; // todo: filestream
  bool verbose = true;
  eng.run(verbose, std::cout);
  
  return 0;
}

