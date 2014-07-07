#include <SBL/Modules/Module_automaton.hpp>

//Code for the module
#include "Factorial_module.hpp"

//Define the manager of this application, which uses a simplistic
//module called Factorial_module
struct My_manager : public SBL::Modules::Module_automaton
{

  typedef SBL::Modules::Module_automaton Base;

  My_manager() : Base("factorial"){}

  // Create the workflow
  void init(void)
  {
    Base::Vertex u = Base::register_module<Factorial_module>();
    Base::set_start_module(u);
    Base::set_step_name(u, "Factorial");
    Base::set_end_module(u);

  }
};//end My_manager


//Run the application
int main(int argc, char *argv[])
{

  My_manager manager;
  manager.init();
  manager.parse_command_line(argc, argv);
  manager.run_application();
  return 0;
}
