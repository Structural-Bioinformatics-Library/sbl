#include <SBL/Modules/Application_manager_base.hpp>
#include "Numbers_file_loader.hpp"
#include "Factorial_module_with_input.hpp"


// Loadind the data used by the module
//i===============================================================================
struct Numbers_file_loader : public SBL::Modules::Application_loader_base
{
  typedef SBL::Modules::Application_loader_base Base;  // First, define required types
  std::string       m_file_name;                       // Name of the file to load
  std::vector<unsigned>  m_numbers;                    // Output type: vector of natural numbers

  Numbers_file_loader(void) : Base("Numbers Loader Options"), m_file_name("")  {
    Base::get_options()->add_options()
      ("numbers-file,f", boost::program_options::value<std::string>(&this->m_file_name), 
       "Input file listing integers");
  }

  //Reimplement the load method of the base class
  bool load(bool verbose, std::ostream& out){
    std::ifstream in(this->m_file_name.c_str());
    std::copy(std::istream_iterator<unsigned>(in), std::istream_iterator<unsigned>(), 
	      std::back_inserter(this->m_numbers));
    in.close();
    return true;
  }

  const std::vector<unsigned>& get_numbers(void)const { return this->m_numbers;  }

};

// The module input and the module itself
//i===============================================================================
class Factorial_module : public Factorial_module_with_input
{
public:

  // Input for this module
  class Factorial_input : public Factorial_module_with_input::Module_input
  {
    typedef Factorial_module_with_input::Module_input Base;
    Numbers_file_loader* m_numbers_loader;
  public:

    //Second define the constructor that will initialize these data
    //structures,
    Module_input(Numbers_file_loader& numbers_loader)
      : Base(), m_numbers_loader(&numbers_loader){}
    
    void build(void){Base::number = this->m_numbers_loader->get_numbers()[0];}
  };
  // Reference name used by the registration mechanism
  typedef Factorial_input Module_input;
};


// The manager
//i===============================================================================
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


// Main
//i===============================================================================
int main(int argc, char *argv[])
{

  My_manager manager;
  manager.parse_command_line(argc, argv);
  manager.run_application();
  return 0;
}
