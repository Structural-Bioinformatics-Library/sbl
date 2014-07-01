#include <SBL/Modules/Module_manager_base.hpp>

// Code for the module
#include "Factorial_module.hpp"


// Define the manager of this application, which uses a simplistic
//module called Factorial_module
struct My_manager : public SBL::Modules::Module_manager_base
{
  // The module used
  Factorial_module  factorial;

  // NB: registered modules are executed in a FIFO fashion
  My_manager()
  {
    SBL::Modules::Module_manager_base::register_module(factorial, "Computing the factorial...", false);
  }
};//end My_manager


//Run the application
int main(int argc, char *argv[])
{

  My_manager manager;
  manager.parse_command_line(argc, argv);
  manager.run_application();
  return 0;
}
