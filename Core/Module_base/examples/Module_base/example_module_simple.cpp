#include <SBL/Modules/Module_automaton.hpp>

// Code for the module
#include "Factorial_module.hpp"
#include "Factorial_module_bis.hpp"

// Define the manager of this application, which uses a simplistic
//module called Factorial_module
struct My_manager : public SBL::Modules::Module_automaton
{

  typedef SBL::Modules::Module_automaton Base;

  // The module used
  Factorial_module  factorial;

  static void join(SBL::Modules::Module_base& m1, SBL::Modules::Module_base& m2)
  {
  }
  static bool is_next(void)
  {
    return true;
  }

  // NB: registered modules are executed in a FIFO fashion
  My_manager() : Base("test")
  {
    Base::register_loader<SBL::Modules::Loader_base>();
    Base::Vertex u = Base::register_module<Factorial_module_bis>();
    Base::Vertex v = Base::register_module(factorial);
    Base::Edge e = Base::join_modules(u, v, &join);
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
