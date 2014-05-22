//! \addExecutableToApplications{sbl-vorpack.exe, Computes the packing of atoms at a given interface, Space_filling_model_packing}

#include <SBL/Models/AB_label_traits.hpp>

#include "Space_filling_model_packing_traits.hpp"
#include "Space_filling_model_packing_manager.hpp"


struct Partners_options_description
{
  std::vector<std::string> partners;
  boost::program_options::options_description get_description(void)const
  {
    boost::program_options::options_description description("Interfaces");
    description.add_options()
      ("partners,P",boost::program_options::value<std::vector<std::string> >(),"Specifying a partner: regexp  [A-Z]+");
    return description;
  }
  
  template <class VariablesMap>
  bool set_partners(const VariablesMap& vm)
  {
    if(vm.count("partners"))
      this->partners = vm["partners"].template as<std::vector<std::string> >();
  return true;
  }
  
  std::vector<std::string>::const_iterator partners_begin(void)const
  {
    return partners.begin();
  }
  
  std::vector<std::string>::const_iterator partners_end(void)const
  {
    return partners.end();
  }
  
  bool is_valid_options(std::string& message)const
  {
    if(partners.size() != 2)
      {
	message = "Error: should be 2 partners";
	return false;
      }
    return true;
  }
  
  std::string get_output_prefix(void)const
  {
    std::string prefix;
    for(unsigned i = 0; i < this->partners.size(); i++)
      prefix += "_P_" + this->partners[i];
    return prefix;
  }

};


typedef T_Space_filling_model_packing_traits<SBL::Models::AB_label_traits, 
			 Partners_options_description>                 Space_filling_model_packing_traits;
typedef T_Space_filling_model_packing_manager<Space_filling_model_packing_traits>                              Space_filling_model_packing_manager;

int main(int argc, char *argv[])
{
  std::string helper = "Not done.";
  Space_filling_model_packing_manager app("sbl-vorpack", helper);
  app.parse_command_line(argc, argv);
  app.run_application();

  return 0;
}
