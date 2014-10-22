#include <SBL/Modules/Module_based_workflow.hpp>
#include "Factorial_module.hpp"

// Loading the data used by the module
//i===============================================================================
class Numbers_file_loader : public SBL::Modules::Loader_base
{
public:
  typedef SBL::Modules::Loader_base Base;  // First, define required types
  std::string       m_file_name;                       // Name of the file to load
  std::vector<unsigned> m_numbers;                    // Output type: vector of natural numbers

  Numbers_file_loader(void) : Base("Numbers Loader Options"), m_file_name("")  {
    Base::get_options()->add_options()
      ("numbers-file,f", boost::program_options::value<std::string>(&this->m_file_name), 
       "Input file listing integers");
  }

  const std::vector<unsigned>& get_numbers(void)const { return this->m_numbers;  }

  //Reimplement the load method of the base class
  bool load(bool verbose, std::ostream& out){
    std::ifstream in(this->m_file_name.c_str());
    std::copy(std::istream_iterator<unsigned>(in), std::istream_iterator<unsigned>(), 
	      std::back_inserter(this->m_numbers));
    in.close();
    return true;
  }

  std::string get_output_prefix(void)const {return "";}

  bool check_options(std::string& message)const{ 
    if(this->m_file_name.compare("") == 0)
      message = "Error: you have to provide an input file name !";
    return (this->m_file_name.compare("") != 0);}


  std::string get_name(void)const {return "Numbers_file_loader";}

};

//Joint linking the loader to the module by setting up the input number of the factorial module.
void set_input_number_for_factorial(SBL::Modules::Loader_base& loader, SBL::Modules::Module_base& module)
{
  ((Factorial_module&)module).m_number = ((Numbers_file_loader&)loader).get_numbers().front();
}

typedef SBL::Modules::Module_based_workflow Workflow;

// Main
//i===============================================================================
int main(int argc, char *argv[])
{

  Workflow workflow("factorial-with-input");

  //creates the loader: it is automatically attached to the Start vertex
  Workflow::Vertex u = workflow.register_loader<Numbers_file_loader>("Numbers Loader");
  Workflow::Vertex v = workflow.register_module<Factorial_module>("Factorial");
  workflow.set_end_module(v);

  //joins the loader to the module by setting up its input number
  workflow.make_loader_flow(u, v, &set_input_number_for_factorial, "set input number");


  workflow.parse_command_line(argc, argv);
  workflow.start();

  return 0;
}
