//! \addExecutableToApplications{sbl-intervor-IGAgW-coarse-grain-one-per-residue.exe, Provide statistics on a coarse grained water mediated IG-Ag molecular interface (2 particles per residue), Space_filling_model_interface}

#include <SBL/Models/IGAg_label_traits.hpp>
#include <SBL/Models/Water_label_traits.hpp>
#include <SBL/Models/Coarse_atom_traits.hpp>

#include "Space_filling_model_interface_traits.hpp"
#include "Space_filling_model_interface_manager.hpp"

struct Partners_options_description
{
  std::vector<std::string> partners;
  boost::program_options::options_description get_description(void)const
  {
    boost::program_options::options_description description("Interfaces");
    description.add_options()
      ("igL",boost::program_options::value<std::string>(),"Specifying the light chain of IG: regexp  [A-Z]+")
      ("igH",boost::program_options::value<std::string>(),"Specifying the heavy chain of IG: regexp  [A-Z]+")
      ("ag",boost::program_options::value<std::string>(),"Specifying Ag: regexp  [A-Z]+");
    return description;
  }

  template <class VariablesMap>
  bool set_partners(const VariablesMap& vm)
  {
    if(vm.count("igL"))
      this->partners.push_back(vm["igL"].template as<std::string>());
    if(vm.count("igH"))
      this->partners.push_back(vm["igH"].template as<std::string>());
    if(vm.count("ag"))
      this->partners.push_back(vm["ag"].template as<std::string>());
    return (partners.size() == 3);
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
    if(partners.size() != 3)
      {
	message = "Error: should be 3 partners";
	return false;
      }
    return true;
  }
  
  std::string get_output_prefix(void)const
  {
    std::string prefix;
    unsigned i = 0;
    for(typename std::vector<std::string>::const_iterator it = partners_begin(); it != partners_end(); it++, i++)
      switch(i)
	{
	case 0 : prefix += "_igL_" + *it; break;
	case 1 : prefix += "_igH_" + *it; break;
	case 2 : prefix += "_ag_" + *it; break;
	}
      
    return prefix;
  }

};

typedef SBL::Models::Coarse_atom_with_epick_traits::
Coarse_atoms_two_barycenters_builder                           ESBTL_particles_builder;

typedef T_Space_filling_model_interface_traits<SBL::Models::IGAg_label_traits, SBL::Models::Water_label_traits, 
			  SBL::Models::Coarse_atom_with_epick_traits, 
			  ESBTL_particles_builder,
			  Partners_options_description>             Space_filling_model_interface_traits;
typedef T_Space_filling_model_interface_manager<Space_filling_model_interface_traits>                    Space_filling_model_interface_manager;

int main(int argc, char *argv[])
{
  std::string specific_help;
  Space_filling_model_interface_manager app("sbl-intervor-IGAgW-coarse-grain-two-per-residue", specific_help);
  app.parse_command_line(argc, argv);
  if(app.get_file_loader().get_atomic_group_radii_filename().compare("") != 0)
    Space_filling_model_interface_traits::Particle_traits::set_atomic_group_radii(app.get_file_loader().get_atomic_group_radii_filename());
  app.run_application();
  return 0;
}
