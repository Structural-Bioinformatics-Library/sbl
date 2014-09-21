#include <iostream>

//Load a PDB file
#include <SBL/Models/PDB_file_loader.hpp>
//Particles definition: a simple atom
#include <SBL/Models/Default_atom_traits.hpp>
//Alpha-complex
#include <SBL/CSB/Alpha_complex_of_molecular_model.hpp>

//Modules
#include <SBL/Modules/Alpha_complex_of_molecular_model_module.hpp>
#include <SBL/Modules/Buried_surface_area_without_label_module.hpp>
#include <SBL/Models/Chains_loop_specifier.hpp>
#include <SBL/Modules/Module_based_workflow.hpp>

//Traits and Modules
struct Traits
{
  typedef SBL::Models::Default_atom_with_epick_traits                             Particle_traits;
  typedef SBL::Models::T_PDB_file_loader<Particle_traits::Molecular_system>       File_loader;
  typedef SBL::CSB::T_Alpha_complex_of_molecular_model<Particle_traits>           Alpha_complex;
  typedef std::vector<Particle_traits::Particle_base>                             Particles_container;

  struct Is_in_partner
  {
    char m_chain;
    inline Is_in_partner() : m_chain(' '){}
    inline void set_chain(char chain){this->m_chain = chain;}
    template <class ParticleHandle> bool operator()(ParticleHandle p)const{return this->m_chain == p->chain_identifier();}
  };//end struct Is_in_partner
};

typedef SBL::Modules::T_Alpha_complex_of_molecular_model_module<Traits>           Alpha_complex_module;
typedef SBL::Modules::T_Buried_surface_area_without_label_module<Traits>          BSA_module;

//Joints
void set_particles_and_radius(SBL::Modules::Loader_base& loader, SBL::Modules::Module_base& module)
{
  Traits::File_loader& file_loader = (Traits::File_loader&)loader;
  Alpha_complex_module& alpha_complex_module = (Alpha_complex_module&)module;
  
  std::copy(file_loader.get_data().get_model(file_loader.get_model_number()).atoms_begin(),
	    file_loader.get_data().get_model(file_loader.get_model_number()).atoms_end(),
	    std::back_inserter(alpha_complex_module.get_particles()));
  
  alpha_complex_module.get_triangulation().set_added_radius(file_loader.get_radius_of_water_probe());    
}
void set_alpha_complex(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
{
  Alpha_complex_module& alpha_complex_module = (Alpha_complex_module&)module_in;
  BSA_module&  bsa_module  = (BSA_module&)module_out;

  bsa_module.get_alpha_complex() = &alpha_complex_module.get_alpha_complex();
}

struct Set_chain_for_BSA : 
  public SBL::Models::T_Chains_loop_specifier<Traits::File_loader>
{
  inline void update_module(SBL::Modules::Loader_base& loader_in, SBL::Modules::Module_base& module_out)
  {
    BSA_module&  bsa_module  = (BSA_module&)module_out;
    bsa_module.get_is_in_partner().set_chain(this->get_chain());
  }
};//end struct Set_chain_for_BSA

int main(int argc, char *argv[]){

  SBL::Modules::Module_based_workflow workflow;
  SBL::Modules::Module_based_workflow::Vertex file_loader = workflow.register_loader<Traits::File_loader>("File Loader");

  SBL::Modules::Module_based_workflow::Vertex alpha_complex_module = workflow.register_module<Alpha_complex_module>("Alpha Complex");

  SBL::Modules::Module_based_workflow::Vertex bsa_module = workflow.register_module<BSA_module>("BSA");  
  workflow.make_module_flow(alpha_complex_module, bsa_module, &set_alpha_complex, "alpha-complex");
  workflow.make_loader_loop_flow(file_loader, bsa_module, Set_chain_for_BSA(), "chains");
  workflow.make_loader_flow(file_loader, alpha_complex_module, &set_particles_and_radius, "particles and radius");
  
  workflow.set_end_module(bsa_module);
  
  workflow.parse_command_line(argc, argv);
  workflow.start();

  return 0;
}

