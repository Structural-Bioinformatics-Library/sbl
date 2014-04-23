//! \addExecutableToApplications{sbl-intervor-ABW-coarse-grain-two-per-residue.exe, Provide statistics on a coarse grained water mediated binary molecular interface (2 particles per residue), Space_filling_model_interface}

#include <SBL/Models/AB_label_traits.hpp>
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

typedef SBL::Models::Coarse_atom_with_epick_traits::
Coarse_atoms_two_barycenters_builder                                ESBTL_particles_builder;

typedef T_Space_filling_model_interface_traits<SBL::Models::AB_label_traits, SBL::Models::Water_label_traits, 
			  SBL::Models::Coarse_atom_with_epick_traits, 
			  ESBTL_particles_builder,
			  Partners_options_description>             Space_filling_model_interface_traits;
typedef T_Space_filling_model_interface_manager<Space_filling_model_interface_traits>                    Space_filling_model_interface_manager;

int main(int argc, char *argv[])
{
  std::string specific_help;
  Space_filling_model_interface_manager app("sbl-intervor-ABW-coarse-grain-two-per-residue", specific_help);
  app.parse_command_line(argc, argv);
  // //set the group radii if needed
  if(app.get_file_loader().get_atomic_group_radii_filename().compare("") != 0)
    Space_filling_model_interface_traits::Particle_traits::set_atomic_group_radii(app.get_file_loader().get_atomic_group_radii_filename());
  app.run_application();
  return 0;
}
