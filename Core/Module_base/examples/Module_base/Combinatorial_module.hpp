#include <SBL/Modules/Module_base.hpp>

// In the sequel, we provide a module computing the combinatorial of two integers
class Combinatorial_module : public SBL::Modules::Module_base
{
public:

  //First, define the input and output types
  
  int         m_number_1;   //Input type: natural number  
  
  int         m_number_2;   //Input type: natural number  

  unsigned    m_combinatorial;//Output type: for the factorial

  //Second, define the command line options of the module

  Combinatorial_module(void)
    : m_number_1(-1), m_number_2(-1), m_combinatorial(1)
  {
  }

  Combinatorial_module(const Combinatorial_module& other)
    : m_number_1(other.m_number_1), m_number_2(other.m_number_2)
  {
  }

  // Third, re-implement the required functions, which are virtual in the base class

  void run(bool verbose, std::ostream& out)
  {
    unsigned f1 = 1;
    for(unsigned i = 1; i <= this->m_number_1; i++)
      f1 *= i;
    unsigned f2 = 1;
    for(unsigned i = 1; i <= this->m_number_2; i++)
      f2 *= i;
    unsigned f3 = 1;
    for(unsigned i = 1; i <= (this->m_number_1 - this->m_number_2); i++)
      f3 *= i;

    this->m_combinatorial = f1 / (f2*f3);
  }

  bool is_runnable(void)const
  {
    return this->m_number_1 > 0 && this->m_number_2 >= 0 && this->m_number_1 > this->m_number_2;
  }

  void statistics(std::ostream& out)
  {
    out << "Combinatorial of " << this->m_number_1 << " over " << this->m_number_2 << " is: " << this->m_combinatorial << std::endl;
  }

  Combinatorial_module* clone(void)const
  {
    return new Combinatorial_module(*this);
  }

};//end Combinatorial_module
