#include <SBL/Modules/Application_loader_base.hpp>
#include <fstream>
#include <algorithm>
#include <iterator>



struct Numbers_file_loader : public SBL::Modules::Application_loader_base
{
  typedef SBL::Modules::Application_loader_base Base;  // First, define required types
  std::string       m_file_name;                       // Name of the file to load
  std::vector<unsigned>  m_numbers;                    // Output type: vector of natural numbers

  Numbers_file_loader(void) : Base("Numbers Loader Options"), m_file_name("")  {
    Base::get_options()->add_options()
      ("numbers-file,f", boost::program_options::value<std::string>(&this->m_file_name), "Input file listing integers");
  }

  //Reimplement the load method of the base class
  bool load(bool verbose, std::ostream& out){
    std::ifstream in(this->m_file_name.c_str());
    std::copy(std::istream_iterator<unsigned>(in), std::istream_iterator<unsigned>(), std::back_inserter(this->m_numbers));
    in.close();
    return true;
  }

  const std::vector<unsigned>& get_numbers(void)const { return this->m_numbers;  }

};
