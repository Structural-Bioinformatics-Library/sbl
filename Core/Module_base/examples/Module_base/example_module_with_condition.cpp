#include <SBL/Modules/Module_based_workflow.hpp>
#include <SBL/Modules/Module_condition.hpp>
template <class Dummy = void>
class T_Factorial_module : public SBL::Modules::Module_base
{
public:

  //First, define the input and output types
  
  static int  s_number;   //Input type: natural number  

  unsigned    m_factorial;//Output type: for the factorial

  int         m_number;

  //Second, define the command line options of the module

  T_Factorial_module(void)
    : SBL::Modules::Module_base(), m_factorial(1), m_number(-1)
  {
  }

  T_Factorial_module(const T_Factorial_module<Dummy>& other)
    : m_number(other.m_number)
  {
  }

  boost::program_options::options_description add_options(void)const
  {
    boost::program_options::options_description options("Factorial Options");
    options.add_options()
      ("number,n", boost::program_options::value<int>(&T_Factorial_module<Dummy>::s_number), "Input number whose factorial is computed");
    return options;
  }

  // Third, re-implement the required functions, which are virtual in the base class
  void run(unsigned verbose, std::ostream& out)
  {
    if(this->m_number < 0)
      {
	this->m_number = 1;
	this->m_factorial = 1;
      }
    this->m_factorial *= this->m_number;
  }

  bool is_runnable(void)const
  {
    return T_Factorial_module<Dummy>::s_number >= 0;
  }

  void statistics(std::ostream& out)
  {
    out << "Factorial of " << m_number << " is: " << this->m_factorial << std::endl;
  }

  T_Factorial_module<Dummy>* clone(void)const
  {
    return new T_Factorial_module<Dummy>(*this);
  }

  std::string get_name(void)const
  {
    return "T_Factorial_module";
  }

};//end Factorial_module

template <class Dummy>
int T_Factorial_module<Dummy>::s_number = -1;

class Factorial_module : public T_Factorial_module<>{};

class Is_computing_factorial
{
public:
  int number;
  int max;
  Is_computing_factorial(void):number(0){}
  bool operator()(void){return number <= max;}
};

typedef SBL::Modules::T_Module_condition<Factorial_module, Is_computing_factorial> Is_computing_factorial_condition;

void update_predicate(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
{
  Is_computing_factorial_condition& is_computing = (Is_computing_factorial_condition&)module_out;
  Factorial_module& factorial_module = *is_computing.get_module();
  is_computing.get_predicate()->number = factorial_module.m_number;
  is_computing.get_predicate()->max = factorial_module.s_number;
}

typedef SBL::Modules::T_Module_disjunction<Is_computing_factorial_condition, SBL::Modules::Module_base> Loop_disjunction_module;

void update_factorial(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
{
  if(((Loop_disjunction_module&)module_in).get_disjunction_1() != NULL)
  {
    Is_computing_factorial_condition& is_computing = *((Loop_disjunction_module&)module_in).get_disjunction_1();
    Factorial_module& factorial_module = *is_computing.get_module();
    factorial_module.m_number = is_computing.get_predicate()->number + 1;
  }
}
//Alias for the workflow class name
typedef SBL::Modules::Module_based_workflow Workflow;

// Main
//i===============================================================================
int main(int argc, char *argv[])
{

  Workflow workflow("factorial-with-condition");
  
  Workflow::Vertex u = workflow.register_module<Factorial_module>("Factorial");

  Is_computing_factorial is_computing;
  Workflow::Vertex v = workflow.make_condition<Factorial_module>(u, is_computing, &update_predicate, "Continue Loop");
  Workflow::Vertex w = workflow.make_disjunction<Is_computing_factorial_condition, SBL::Modules::Module_base>(v, workflow.get_start_vertex());
  
  workflow.make_module_flow(w, u, &update_factorial, "decrement counter");
  workflow.set_end_module(u);

  workflow.parse_command_line(argc, argv);
  workflow.start();

  return 0;
}

