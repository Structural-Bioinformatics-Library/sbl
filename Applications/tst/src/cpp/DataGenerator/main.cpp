#include "Application_manager_datagenerator.h"


using namespace std;

int main(int argc, char **argv) {
  Application_manager_datagenerator app;
 
  app.parse_command_line(argc, argv);
  app.run_application();
  
  return EXIT_SUCCESS;
}
 
