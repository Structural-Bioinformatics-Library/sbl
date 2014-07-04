#include <SBL/Modules/Module_base.hpp>


// Defining a simple module requires three steps:
// -- First, define required types and in particular the Module_input class
// -- Second, defint the internal and output types
// -- Third, re-implement the required functions, which are virtual in the base class

// In the sequel, we provide a module computing the factorial of an integer
class Factorial_module_with_input : public SBL::Modules::Module_base
{
public:

  // First, define required types
  typedef SBL::Modules::Module_base Base;
  
  // Second, define the internal and output types

  //Input type: input of the factorial
  int         m_input_number;

  //Output type: for the factorial
  unsigned    m_factorial;

  // Third, re-implement the required functions, which are virtual in the base class

  //Construction by initializing the Base class: there is no argument given to
  //the constructor of the base class, meaning that there is no command line option associated to this module
  Factorial_module_with_input(void)  : Base(), m_factorial(0), m_input_number(-1)
  {
  }

  void set_input_number(int input_number)
  {
    this->m_input_number = input_number;
  }

  bool is_runnable(void)const
  {
    return this->m_input_number >= 0;
  }

  //Reimplement the run method of the base class: the input argument has to be cast to the input type of this module.
  void run(bool verbose, std::ostream& out)
  {
    this->m_factorial = 1;
    for(unsigned i = 1; i < this->m_input_number; i++)
      this->m_factorial *= i;
  }

  void reset(void)
  {
    this->m_input_number = -1;
  }

  //Reimplement the statistics method of the base class
  void statistics(std::ostream& out)
  {
    out << "Factorial is " << this->m_factorial << std::endl;
  }

};//end Factorial_module_with_input
