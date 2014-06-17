#include <SBL/Modules/Application_module_base.hpp>


// Defining a simple module requires three steps:
// -- First, define required types and in particular the Module_input class
// -- Second, defint the internal and output types
// -- Third, re-implement the required functions, which are virtual in the base class

// In the sequel, we provide a module computing the factorial of an integer
template <class Traits>
class T_Factorial_with_input_module : public SBL::Modules::Application_module_base
{
public:

  // First, define required types
  typedef SBL::Modules::Application_module_base Base;

  //Input base for this module: declares the inputs 
  class Module_input_base : public Base::Module_input
  {
  public:
    unsigned number;
  };

  //Input for this module: it specializes the input base class and defines the method build for building the input. 
  typedef typename Traits::template Factorial_with_input_module_input<Module_input_base> Module_input;



  // Second, define the internal and output types

  //Output type: for the factorial
  unsigned    m_factorial;

  // Third, re-implement the required functions, which are virtual in the base class

  //Construction by initializing the Base class: there is no argument given to
  //the constructor of the base class, meaning that there is no command line option associated to this module
  T_Factorial_with_input_module(void)
    : Base(), m_factorial(1)
  {
  }

  //Reimplement the run method of the base class: the input argument has to be cast to the input type of this module.
  void run(Base::Module_input* input, bool verbose, std::ostream& out)
  {
    Module_input* input_spe = (Module_input*)input;
    this->m_factorial = 1;
    for(unsigned i = 1; i < input_spe->number; i++)
      this->m_factorial *= i;
  }

  //Reimplement the statistics method of the base class
  void statistics(std::ostream& out)
  {
    out << "Factorial is " << this->m_factorial << std::endl;
  }

};//end T_Factorial_with_input_module
