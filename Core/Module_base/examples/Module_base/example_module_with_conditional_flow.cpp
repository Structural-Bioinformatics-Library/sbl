#include <SBL/Modules/Module_based_workflow.hpp>
#include "Factorial_module.hpp"
#include "Combinatorial_module.hpp"

// Loading the data used by the module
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



//Joint linking the loader to the module by setting up the input number of the factorial module.
struct Set_input_number_for_factorial
{
  //(i) checking the condition
  bool operator()(SBL::Modules::Loader_base& loader)const{return((Numbers_file_loader&)loader).get_numbers().size() == 1;}

  //(ii) updating the input of the module, and updating the increment of the loop
  void operator()(SBL::Modules::Loader_base& loader, SBL::Modules::Module_base& module)
  { 
    ((Factorial_module&)module).m_number = ((Numbers_file_loader&)loader).get_numbers().front();
  }

};//end Set_input_number_for_factorial

//Joint linking the loader to the module by setting up the input number of the combinatorial module.
struct Set_input_number_for_combinatorial
{
  //(i) checking the condition
  bool operator()(SBL::Modules::Loader_base& loader)const{return ((Numbers_file_loader&)loader).get_numbers().size() == 2;}

  //(ii) updating the input of the module, and updating the increment of the loop
  void operator()(SBL::Modules::Loader_base& loader, SBL::Modules::Module_base& module)
  { 
    ((Combinatorial_module&)module).m_number_1 = ((Numbers_file_loader&)loader).get_numbers().front();
    ((Combinatorial_module&)module).m_number_2 = ((Numbers_file_loader&)loader).get_numbers().back();
  }

};//end Set_input_number_for_factorial

//Alias fot the workflow class name
typedef SBL::Modules::Module_based_workflow Workflow;

// Main
//i===============================================================================
int main(int argc, char *argv[])
{

  Workflow workflow("factorial-with-loop");

  Workflow::Vertex u = workflow.register_loader<Numbers_file_loader>("Numbers Loader");
  Workflow::Vertex v = workflow.register_module<Factorial_module>("Factorial");
  Workflow::Vertex w = workflow.register_module<Combinatorial_module>("Combinatorial");
  workflow.set_end_module(v);
  workflow.set_end_module(w);

  //joins the loader to the module by making a loop
  workflow.make_loader_conditional_flow(u, v, Set_input_number_for_factorial(), "Conditional: 1 input number");
  workflow.make_loader_conditional_flow(u, w, Set_input_number_for_combinatorial(), "Conditional: 2 input numbers");


  workflow.parse_command_line(argc, argv);
  workflow.start();

  return 0;
}

