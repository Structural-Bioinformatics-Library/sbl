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
  }
};//end My_manager


//Run the application
int main(int argc, char *argv[])
{

  My_manager manager;
  
  //manager.register_loader<SBL::Modules::Loader_base>();
  My_manager::Vertex u = manager.register_module(manager.factorial);
  manager.set_start_module(u);
  manager.set_step_name(u, "Factorial");
  My_manager::Vertex v = manager.register_module<Factorial_module_bis>();
  manager.set_step_name(v, "Factorial Bis");
  My_manager::Edge e = manager.join_modules(u, v, &manager.join);
  manager.set_end_module(v);
  
  manager.parse_command_line(argc, argv);
  manager.run_application();
  return 0;
}
