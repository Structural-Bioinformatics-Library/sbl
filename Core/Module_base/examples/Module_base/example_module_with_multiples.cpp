#include <SBL/Modules/Application_manager_base.hpp>
#include <SBL/Modules/Application_module_base_multiple.hpp>
#include "Numbers_file_loader.hpp"
#include "Factorial_module_with_input.hpp"

class Factorial_module : public Factorial_module_with_input
{
public:
  class Module_input : public Factorial_module_with_input::Module_input
  {
    typedef Factorial_module_with_input::Module_input Base;
    Numbers_file_loader* m_numbers_loader;
  public:

    //Second define the constructor that will initialize these data
    //structures,
    Module_input(Numbers_file_loader& numbers_loader)
      : Base(), m_numbers_loader(&numbers_loader){}
    Module_input(unsigned i)
      : Base(), m_numbers_loader(NULL){Base::number = i;}

    template <class OutputIterator> 
    OutputIterator build(OutputIterator out)
    {
      for(unsigned i = 0; i < this->m_numbers_loader->get_numbers().size(); i++)
	{
	  std::ostringstream oss; oss << "Number " << this->m_numbers_loader->get_numbers()[i];
	  *out = std::make_pair(oss.str(),  Module_input(this->m_numbers_loader->get_numbers()[i]));
	}
      return out;
    }
  };
};

typedef SBL::Modules::T_Application_module_base_multiple<Factorial_module>  Factorial_modules;



// First, define the manager of this application, which uses a file
// loader for numbers listed in a file, and  a simplistic module called Factorial_module
class My_manager : public SBL::Modules::Application_manager_base
{

public:

  typedef SBL::Modules::Application_manager_base Base;

  // The file loader used for loading integers
  Numbers_file_loader numbers_loader;

  // The Factorial_module itself
  Factorial_modules    factorials;

  // Initialize the manager by initializing the input of the Factorial_module class
  My_manager(void)   
    : Base("example_module_with_multiples")
  {
    //add the file loader to the manager
    Base::add_loader(numbers_loader);

    //add the module to the manager
    Base::add_module(factorials, Factorial_module::Module_input(numbers_loader), "Computing the factorials...", false);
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
