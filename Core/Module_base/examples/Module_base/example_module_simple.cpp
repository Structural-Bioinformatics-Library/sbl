#include <SBL/Modules/Application_manager_base.hpp>

// Code for the module
#include "Factorial_module.hpp"


// First, define the manager of this application, which uses 
// a simplistic module called Factorial_module
class My_manager : public SBL::Modules::Application_manager_base
{

public:
  // A type
  typedef SBL::Modules::Application_manager_base Base;

  // The module used
  Factorial_module  factorial;

  // NB: registered modules are executed in a FIFO fasion
  My_manager(void)   : Base("example_module_simple")
  {
    Base::add_module(factorial, "Computing the factorial...");
  }
};//end My_manager


//Second, run the application
int main(int argc, char *argv[])
{

  My_manager manager;
  manager.parse_command_line(argc, argv);
  manager.run_application();
  return 0;
}
