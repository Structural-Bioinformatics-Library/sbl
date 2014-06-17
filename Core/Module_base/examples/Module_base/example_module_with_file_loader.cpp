#include <SBL/Modules/Application_manager_base.hpp>
#include "Numbers_file_loader.hpp"
#include "Factorial_with_input_module.hpp"

class Factorial_module : public Factorial_with_input_module
{
public:
  class Module_input : public Factorial_with_input_module::Module_input
  {
    typedef Factorial_with_input_module::Module_input Base;
    Numbers_file_loader* m_numbers_loader;
  public:

    //Second define the constructor that will initialize these data
    //structures,
    Module_input(Numbers_file_loader& numbers_loader)
      : Base(), m_numbers_loader(&numbers_loader){}
    void build(void){Base::number = this->m_numbers_loader->get_numbers()[0];}
  };
};



// First, define the manager of this application, which uses a file
// loader for numbers listed in a file, and  a simplistic module called Factorial_module
class My_manager : public SBL::Modules::Application_manager_base
{

public:

  typedef SBL::Modules::Application_manager_base Base;

  // The file loader used for loading integers
  Numbers_file_loader numbers_loader;

  // The Factorial_module itself
  Factorial_module    factorial;

  // Initialize the manager by initializing the input of the Factorial_module class
  My_manager(void)   
    : Base("example_module_with_file_loader")
  {
    //add the file loader to the manager
    Base::add_loader(numbers_loader);

    //add the module to the manager
    Base::add_module(factorial, Factorial_module::Module_input(numbers_loader), "Computing the factorial...", false);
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
