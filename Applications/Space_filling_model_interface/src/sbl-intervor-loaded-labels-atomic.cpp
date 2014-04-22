//! \addExecutableToApplications{sbl-intervor-loaded-labels-atomic.exe, Provide statistics on molecular interfaces with loaded labels from a file, Space_filling_model_interface}

#include <SBL/Models/Loaded_label_traits.hpp>
#include <SBL/Models/Water_label_traits.hpp>
#include <SBL/Models/Default_atom_traits.hpp>

#include "Space_filling_model_interface_traits.hpp"
#include "Space_filling_model_interface_manager.hpp"

struct Partners_options_description
{
  std::vector<std::string> partners;
  std::string filename;
  boost::program_options::options_description get_description(void)const
  {
    boost::program_options::options_description description("Interfaces");
    description.add_options()
      ("partner-labels-file,P",boost::program_options::value<std::string >(),"Partner Labels Specification File");
    return description;
  }
  
  template <class VariablesMap>
  bool set_partners(const VariablesMap& vm)
  {
    if(vm.count("partner-labels-file"))
      {
	filename = vm["partner-labels-file"].template as<std::string>();
	try
	  {
	    SBL::Models::Loaded_label_traits::load_labels_from_file(filename);
	  }
	catch(std::exception e)
	  {
	    std::cerr << "Error while loading the Partner Labels Specification File" << std::endl;
	    exit(EXIT_FAILURE);
	  }
	return true;
      }
    else
      return false;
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
    if(filename.compare("") == 0)
      {
	message = "Error: you should provide a Partner Labels Specification File";
	return false;
      }
    return true;
  }
  
  
  std::string get_output_prefix(void)const
  {
    if(filename.compare("") != 0)
      {
	std::ostringstream prefix_oss;
	int i = filename.find_last_of('/');
	if(i == std::string::npos) i = 0;
	else i+=1;
	int j = filename.find_last_of('.');
	if(j == std::string::npos)  j = filename.size();
	std::string sub_file_name = filename.substr(i, j - i);
	prefix_oss << "_P_" << sub_file_name << "_";
	return prefix_oss.str();
      }
    else
      return "";
  }

};

typedef SBL::Models::Default_atom_with_epick_traits::
Default_atoms_builder                     ESBTL_particles_builder;

typedef T_Space_filling_model_interface_traits<SBL::Models::Loaded_label_traits, SBL::Models::Water_label_traits, 
			  SBL::Models::Default_atom_with_epick_traits, 
			  ESBTL_particles_builder,
			  Partners_options_description>         Space_filling_model_interface_traits;
typedef T_Space_filling_model_interface_manager<Space_filling_model_interface_traits>                    Space_filling_model_interface_manager;

int main(int argc, char *argv[])
{
  std::string specific_help;
  Space_filling_model_interface_manager app("sbl-intervor-loaded-labels-atomic", specific_help);
  app.parse_command_line(argc, argv);
  // //set the group radii if needed
  if(app.get_file_loader().get_atomic_group_radii_filename().compare("") != 0)
    Space_filling_model_interface_traits::Particle_traits::set_atomic_group_radii(app.get_file_loader().get_atomic_group_radii_filename());
  app.run_application();

  return 0;
}
