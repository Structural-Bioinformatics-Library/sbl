#include <SBL/Modules/Application_module_base.hpp>


// Defining a simple module requires three steps:
// -- First, define required types
// -- Second, defint the input and output types
// -- Third, re-implement the required functions, which are virtual in the base class

// In the sequel, we provide a module computing the factorial of an integer
class Factorial_module : public SBL::Modules::Application_module_base
{
public:

  // First, define required types
  typedef SBL::Modules::Application_module_base Base;

  // Second, defint the input and output types

  //Input type: natural number  
  unsigned    m_number;
  //Output type: for the factorial
  unsigned    m_factorial;

  // Third, re-implement the required functions, which are virtual in the base class

  //Construction by initializing the Base class: the argument given to
  //the constructor of the base class is the title of the options
  //description. If none is given, there is no option at all.
  Factorial_module(void)
    : Base("Factorial Options"),  m_number(0), m_factorial(1)
  {
    //Add the options specific to this module.
    Base::get_options()->add_options()
      ("number,n", boost::program_options::value<unsigned>(&this->m_number), "Input number whose factorial iis computed");
  }

  //Reimplement the run method of the base class
  void run(Base::Module_input* input, bool verbose, std::ostream& out)
  {
    this->m_factorial = 1;
    for(unsigned i = 1; i < this->m_number; i++)
      this->m_factorial *= i;
  }

  //Reimplement the statistics method of the base class
  void statistics(std::ostream& out)
  {
    out << "Factorial of " << this->m_number << " is: " << this->m_factorial << std::endl;
  }

};//end Factorial_module
