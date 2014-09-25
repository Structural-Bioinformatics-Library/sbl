#include <SBL/Modules/Module_base.hpp>

// In the sequel, we provide a module computing the factorial of an integer
class Factorial_module : public SBL::Modules::Module_base
{
public:

  //First, define the input and output types
  
  int         m_number;   //Input type: natural number  

  unsigned    m_factorial;//Output type: for the factorial

  //Second, define the command line options of the module

  Factorial_module(void)
    : SBL::Modules::Module_base("Factorial Options"), m_number(-1), m_factorial(1)
  {
    SBL::Modules::Module_base::get_options()->add_options()
      ("number,n", boost::program_options::value<int>(&this->m_number), "Input number whose factorial is computed");
  }

  Factorial_module(const Factorial_module& other)
    : m_number(other.m_number)
  {
  }

  // Third, re-implement the required functions, which are virtual in the base class
  void run(bool verbose, std::ostream& out)
  {
    this->m_factorial = 1;
    for(unsigned i = 1; i <= this->m_number; i++)
      this->m_factorial *= i;
  }

  bool is_runnable(void)const
  {
    return this->m_number >= 0;
  }

  void statistics(std::ostream& out)
  {
    out << "Factorial of " << this->m_number << " is: " << this->m_factorial << std::endl;
  }

  Factorial_module* clone(void)const
  {
    return new Factorial_module(*this);
  }

  std::string get_name(void)const
  {
    return "Factorial_module";
  }

};//end Factorial_module
