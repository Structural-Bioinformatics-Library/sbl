#include "Application_manager_blind_sheller.cpp"

/*!


./blind_sheller.exe -f pdb/ala5.pdb -s 2

**/


int main(int argc, char *argv[])
{

  Application_manager_blind_sheller app;
 
  app.parse_command_line(argc, argv);
  app.run_application();
  
  return EXIT_SUCCESS;
}
 
