#include <SBL/Modules/Module_automaton.hpp>
#include "Factorial_module_with_input.hpp"


// Loadind the data used by the module
//i===============================================================================
struct Numbers_file_loader : public SBL::Modules::Loader_base
{
  typedef SBL::Modules::Loader_base Base;  // First, define required types
  std::string       m_file_name;                       // Name of the file to load
  std::vector<unsigned> m_numbers;                    // Output type: vector of natural numbers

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

void set_factorial(SBL::Modules::Loader_base& loader, SBL::Modules::Module_base& module)
{
  ((Factorial_module_with_input&)module).set_input_number(((Numbers_file_loader&)loader).get_numbers().front());
}

// The manager
//i===============================================================================
// First, define the manager of this application, which uses a file
// loader for numbers listed in a file, and  a simplistic module called Factorial_module
class My_manager : public SBL::Modules::Module_automaton
{
};//end My_manager


// Main
//i===============================================================================
int main(int argc, char *argv[])
{

  My_manager manager;
  My_manager::Vertex u = manager.register_loader<Numbers_file_loader>();
  manager.set_step_name(u, "Numbers Loader");
  My_manager::Vertex v = manager.register_module<Factorial_module_with_input>();
  manager.set_step_name(v, "Factorial");
  manager.join_loader_to_module(u, v, &set_factorial);
  manager.set_end_module(v);

  manager.parse_command_line(argc, argv);
  manager.run_application();
  return 0;
}
