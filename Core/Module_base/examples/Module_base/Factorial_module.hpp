#include <SBL/Modules/Module_base.hpp>

// In the sequel, we provide a module computing the factorial of an integer
class Factorial_module : public SBL::Modules::Module_base
{
public:

  //First, define the input and output types
  
  unsigned    m_number;   //Input type: natural number  
  unsigned    m_factorial;//Output type: for the factorial

  //Second, define the command line options of the module

  Factorial_module(void)
    : SBL::Modules::Module_base("Factorial Options"), m_number(0), m_factorial(1)
  {
    SBL::Modules::Module_base::get_options()->add_options()
      ("number,n", boost::program_options::value<unsigned>(&this->m_number), "Input number whose factorial iis computed");
  }

  // Third, re-implement the required functions, which are virtual in the base class

  void run(bool verbose, std::ostream& out)
  {
    this->m_factorial = 1;
    for(unsigned i = 1; i <= this->m_number; i++)
      this->m_factorial *= i;
  }

  void statistics(std::ostream& out)
  {
    out << "Factorial of " << this->m_number << " is: " << this->m_factorial << std::endl;
  }

};//end Factorial_module
