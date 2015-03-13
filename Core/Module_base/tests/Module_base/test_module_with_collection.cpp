#include <SBL/Modules/Module_based_workflow.hpp>
#include <SBL/Modules/Modules_collection.hpp>

#include "Factorial_module.hpp"

// Loading the data used by the module
//i===============================================================================
class Numbers_file_loader : public SBL::Modules::Loader_base
{
public:
  typedef SBL::Modules::Loader_base Base;  // First, define required types
  static std::string       s_file_name;                       // Name of the file to load
  std::vector<unsigned> m_numbers;                    // Output type: vector of natural numbers

  Numbers_file_loader(void) : Base()  {}
  boost::program_options::options_description add_options(void)const
  {
    boost::program_options::options_description options("Numbers Loader Options");
    options.add_options()
      ("numbers-file,f", boost::program_options::value<std::string>(&Numbers_file_loader::s_file_name), 
       "Input file listing integers");
    return options;
  }


  const std::vector<unsigned>& get_numbers(void)const { return this->m_numbers;  }

  //Reimplement the load method of the base class
  bool load(bool verbose, std::ostream& out){
    std::ifstream in(Numbers_file_loader::s_file_name.c_str());
    std::copy(std::istream_iterator<unsigned>(in), std::istream_iterator<unsigned>(), 
	      std::back_inserter(this->m_numbers));
    in.close();
    return true;
  }

  std::string get_output_prefix(void)const {return "";}

  bool check_options(std::string& message)const{ 
    if(Numbers_file_loader::s_file_name.compare("") == 0)
      message = "Error: you have to provide an input file name !";
    return (Numbers_file_loader::s_file_name.compare("") != 0);}


  std::string get_name(void)const {return "Numbers_file_loader";}

};

std::string Numbers_file_loader::s_file_name = "";


//Joint linking the loader to the module by setting up the input number of the factorial module.
class Set_input_number_for_factorial
{
public:
  void operator()(T_Factorial_module<>& module, int number)const
  {
    module.m_number = number;
  }
};//end Set_input_number_for_factorial

typedef SBL::Modules::T_Modules_collection<T_Factorial_module<>, Set_input_number_for_factorial> Factorial_modules_collection;

//Alias fot the workflow class name
typedef SBL::Modules::Module_based_workflow Workflow;

// Main
//i===============================================================================
int main(int argc, char *argv[])
{

  Workflow workflow("factorial-with-collection");

  Numbers_file_loader* loader = workflow.register_loader<Numbers_file_loader>("Numbers Loader");
  Workflow::Vertex v = workflow.register_module<Factorial_modules_collection>("Factorial");
  workflow.set_start_module(v);
  workflow.set_end_module(v);


  workflow.parse_command_line(argc, argv);
  workflow.load();
  ((Factorial_modules_collection&)workflow.get_module(v)).set_individual_inputs(loader->get_numbers().begin(), loader->get_numbers().end());
  workflow.start();

  return 0;
}

