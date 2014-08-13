//! \addExecutableToApplications{sbl-intervor-IGAgW-fine-grained-atomic.exe, Provide statistics on a water mediated IG-Ag molecular interface\, hierarchically divided by L/H chain and individual CDR/FR, Space_filling_model_interface}

#include <SBL/Models/Default_atom_traits.hpp>
#include <SBL/Models/IGAg_fine_grained_label_traits.hpp>
#include <SBL/Models/Water_label_traits.hpp>
#include "Space_filling_model_interface_manager.hpp"
// #include "Space_filling_model_interface_manager_extra_stats.hpp"

typedef SBL::Models::Default_atom_with_epick_traits                        Particle_traits_base;
// typedef SBL::Models::Default_atom_with_exact_traits                        Particle_traits_base;
typedef SBL::Models::IGAg_fine_grained_label_traits                        Partner_labels_traits;
typedef SBL::Models::Water_label_traits                                    Mediator_labels_traits;
typedef SBL::Models::Default_atom_with_epick_traits::Default_atoms_builder Particles_builder;
// typedef SBL::Models::Default_atom_with_exact_traits::Default_atoms_builder Particles_builder;

typedef T_Space_filling_model_interface_traits<Particle_traits_base,
					       Partner_labels_traits,
					       Mediator_labels_traits,
					       Particles_builder>          Traits;


typedef T_Space_filling_model_interface_manager<Traits>                    Manager;

int main(int argc, char *argv[])
{
  Manager manager("sbl-intervor-IGAgW-fine-grained-atomic", "");
  manager.parse_command_line(argc, argv);
  manager.run_application();

  // manager.ratio_of_atoms_at_interface_by_label();

  return 0;
}



/*
std::string specific_help;
 Space_filling_model_interface_manager app("sbl-intervor-IGAgW-fine-grained-atomic", specific_help);
 app.parse_command_line(argc, argv);
 //set the group radii if needed
 if(app.get_file_loader().get_atomic_group_radii_filename().compare("") != 0)
   Space_filling_model_interface_traits::Particle_traits::set_atomic_group_radii(app.get_file_loader().get_atomic_group_radii_filename());
 app.run_application();
 return 0;
}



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
	message = "Error: should be 3 partners: one H chain, one L chain and one or more Ag chains.";
	return false;
      }
    return true;
  }
  
  std::string get_output_prefix(void)const
  {
    std::string prefix;
    unsigned i = 0;
    for(typename std::vector<std::string>::const_iterator it = partners.begin(); it != partners.end(); it++, i++)
      switch(i)
	{
	case 0 : prefix += "_igL_" + *it; break;
	case 1 : prefix += "_igH_" + *it; break;
	case 2 : prefix += "_ag_" + *it; break;
	}
      
    return prefix;
  }

};
 */
