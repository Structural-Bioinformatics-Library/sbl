#include <SBL/Modules/Application_loader_base.hpp>
#include <fstream>
#include <algorithm>
#include <iterator>


// Defining a simple module requires four steps:
// -- First, define required types
// -- Second, define the input file name and output types
// -- Third, re-implement the required functions, which are virtual in the base class
// -- Fourth, give access to the loaded data

// In the sequel, we provide a module computing the factorial of an integer
class Numbers_file_loader : public SBL::Modules::Application_loader_base
{
public:

  // First, define required types
  typedef SBL::Modules::Application_loader_base Base;

  // Second, define the input file name and output types

  //Name of the file to load
  std::string       m_file_name;

  //Output type: vector of natural numbers
  std::vector<unsigned>  m_numbers;

  // Third, re-implement the required functions, which are virtual in the base class

  //Construction by initializing the Base class: the argument given to
  //the constructor of the base class is the title of the options
  //description.
  Numbers_file_loader(void)
    : Base("Numbers Loader Options"), m_file_name("")
  {
    //Add the options specific to this module.
    Base::get_options()->add_options()
      ("numbers-file,f", boost::program_options::value<std::string>(&this->m_file_name), "Input file listing integers");
  }

  //Reimplement the load method of the base class
  bool load(bool verbose, std::ostream& out)
  {
    if(verbose)
      out << "Loading numbers..." << std::endl;
    std::ifstream in(this->m_file_name.c_str());
    std::copy(std::istream_iterator<unsigned>(in), std::istream_iterator<unsigned>(), std::back_inserter(this->m_numbers));
    in.close();

    if(verbose)
      out << this->m_numbers.size() << " numbers loaded." << std::endl;

    return true;
  }

  //Fourth, give access to the loaded data

  const std::vector<unsigned>& get_numbers(void)const
  {
    return this->m_numbers;
  }

};//end Factorial_module
