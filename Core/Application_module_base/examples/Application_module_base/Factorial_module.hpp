#include <SBL/Modules/Application_module_base.hpp>

//First, define the module
class Factorial_module : public SBL::Modules::Application_module_base
{

public:

  //The base class declaring the base functionality of a module.
  typedef SBL::Modules::Application_module_base Base;

  //Input natural number
  unsigned    m_number;

  //Output factorial ofthe input number
  unsigned    m_factorial;

  //Construction by initializing the Base class: the argument given to
  //the constructor of the base class is the title of the options
  //description. If none is given, there is no option at all.
  Factorial_module(void)
    : Base("Factorial Options"),
      m_number(0),
      m_factorial(1)
  {
    //Add the options specific to this module.
    Base::get_options()->add_options()
      ("number,n", boost::program_options::value<unsigned>(&this->m_number), "Input number from which is computed the factorial");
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
