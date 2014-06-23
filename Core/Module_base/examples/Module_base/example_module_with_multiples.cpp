#include <SBL/Modules/Module_manager_base.hpp>
#include <SBL/Modules/Module_multiple_base.hpp>
#include "Factorial_module_with_input.hpp"

// Loadind the data used by the module
//i===============================================================================
struct Numbers_file_loader : public SBL::Modules::Loader_base
{
  typedef SBL::Modules::Loader_base Base;  // First, define required types
  std::string       m_file_name;                       // Name of the file to load
  std::vector<unsigned>  m_numbers;                    // Output type: vector of natural numbers

  //Second, define the command line options
  Numbers_file_loader(void) : Base("Numbers Loader Options"), m_file_name("")  {
    Base::get_options()->add_options()
      ("numbers-file,f", boost::program_options::value<std::string>(&this->m_file_name), 
       "Input file listing integers");
  }

  //Third, reimplement the load method of the base class
  bool load(bool verbose, std::ostream& out){
    std::ifstream in(this->m_file_name.c_str());
    std::copy(std::istream_iterator<unsigned>(in), std::istream_iterator<unsigned>(), 
	      std::back_inserter(this->m_numbers));
    in.close();
    return true;
  }

  //Fourth, give access to the loaded data
  const std::vector<unsigned>& get_numbers(void)const { return this->m_numbers;  }

};





class Factorial_module : public Factorial_module_with_input
{
public:
  class Factorial_input : public Factorial_module_with_input::Factorial_input
  {
    typedef Factorial_module_with_input::Factorial_input Base;
    Numbers_file_loader* m_numbers_loader;
  public:

    //Second define the constructor that will initialize these data
    //structures,
    Factorial_input(Numbers_file_loader& numbers_loader)
      : Base(), m_numbers_loader(&numbers_loader){}
    Factorial_input(unsigned i)
      : Base(), m_numbers_loader(NULL){Base::number = i;}

    template <class OutputIterator> 
    OutputIterator build(OutputIterator out)
    {
      for(unsigned i = 0; i < this->m_numbers_loader->get_numbers().size(); i++)
	{
	  std::ostringstream oss; oss << "Number " << this->m_numbers_loader->get_numbers()[i];
	  *out = std::make_pair(oss.str(),  Factorial_input(this->m_numbers_loader->get_numbers()[i]));
	}
      return out;
    }
  };

  typedef Factorial_input Module_input;
};

typedef SBL::Modules::T_Module_multiple_base<Factorial_module>  Factorial_modules;



// First, define the manager of this application, which uses a file
// loader for numbers listed in a file, and  a simplistic module called Factorial_module
class My_manager : public SBL::Modules::Module_manager_base
{

public:

  typedef SBL::Modules::Module_manager_base Base;

  // The file loader used for loading integers
  Numbers_file_loader numbers_loader;

  // The Factorial_module itself
  Factorial_modules    factorials;

  // Initialize the manager by initializing the input of the Factorial_module class
  My_manager()
  {
    //add the file loader to the manager
    Base::register_loader(numbers_loader);

    //add the module to the manager
    Base::register_module(factorials, Factorial_module::Factorial_input(numbers_loader), "Computing the factorials...", false);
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
