#include "Application_manager.hpp"

int main(int argc, char *argv[])
{
  Application_manager app;
  app.parse_command_line(argc, argv);
  app.run_application();
  return 0;
}
