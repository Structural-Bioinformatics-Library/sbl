#include <SBL/Modules/Application_manager_base.hpp>
#include <SBL/Modules/Application_module_base_multiple.hpp>
#include "Numbers_file_loader.hpp"
#include "Factorial_with_input_module.hpp"

// First, define the traits of this application, which defines the
// build of the input of the module called Factorial_with_input_module
class My_traits
{

public:

  //An input is templated by a base module's input class that it
  //inherits from. Three steps are required:
  //-- First declare from which data structures the input of this module will be infered,
  //-- Second define the constructor that will initialize these data structures,
  //-- Third reimplement the build method that set the input of the module from these data structures.
  template <class ModuleInputBase> class Factorial_with_input_module_input : public ModuleInputBase
  {

    typedef Factorial_with_input_module_input<ModuleInputBase> Self;

    //First declare from which data structures the input of this
    //module will be infered,

    Numbers_file_loader* m_numbers_loader;

  public:

    //Second define the constructor that will initialize these data
    //structures,

    Factorial_with_input_module_input(Numbers_file_loader& numbers_loader)
      : ModuleInputBase(), m_numbers_loader(&numbers_loader){}

    Factorial_with_input_module_input(unsigned n)
      : ModuleInputBase(), m_numbers_loader(NULL){ModuleInputBase::number = n;}

    //Third reimplement the build() method that set the input of the
    //module from these data structures.

    template <class OutputIterator> 
    OutputIterator build(OutputIterator out)
    {
      for(unsigned i = 0; i < this->m_numbers_loader->get_numbers().size(); i++)
	{
	  std::ostringstream oss; oss << "Number " << this->m_numbers_loader->get_numbers()[i];
	  *out = std::make_pair(oss.str(), Self(this->m_numbers_loader->get_numbers()[i]));
	}
      return out;
    }
    
  };

};


typedef T_Factorial_with_input_module<My_traits>                            Factorial_module;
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
