#include "Application_manager_blind.h"

int main(int argc, char **argv) {
  Application_manager_blind app;
 
  app.parse_command_line(argc, argv);
  app.run_application();
  
  return EXIT_SUCCESS;
}
