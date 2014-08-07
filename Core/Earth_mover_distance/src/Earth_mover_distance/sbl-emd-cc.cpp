#include "EMD_CC_manager.hpp"

int main(int argc, char *argv[])
{
  Application_manager_greedy app;
 
  app.parse_command_line(argc, argv);
  app.run_application();
  
  return EXIT_SUCCESS;
}
 
