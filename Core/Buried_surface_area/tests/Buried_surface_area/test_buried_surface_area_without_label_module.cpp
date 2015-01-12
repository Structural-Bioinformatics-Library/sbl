#include <iostream>

//Load a PDB file
#include <SBL/Models/PDB_file_loader.hpp>
//Particles definition: a simple atom
#include <SBL/Models/Default_annotated_atom_traits.hpp>

//Annotations as radius
#include <SBL/Models/Particle_annotator_collector.hpp>
#include <SBL/Models/Radius_annotator_for_particles_with_annotated_name.hpp>
#include <SBL/Models/Name_annotator_for_atoms.hpp>

//Alpha-complex
#include <SBL/CSB/Alpha_complex_of_molecular_model.hpp>

//Modules
#include <SBL/Modules/Alpha_complex_of_molecular_model_module.hpp>
#include <SBL/Modules/Buried_surface_area_without_label_module.hpp>
#include <SBL/Models/Chains_loop_specifier.hpp>
#include <SBL/Modules/Module_based_workflow.hpp>

//Traits and Modules
class Traits
{
public:
  typedef SBL::Models::Default_annotated_atom_with_epick_traits                   Particle_traits;
  typedef SBL::Models::T_PDB_file_loader<Particle_traits::Molecular_system>       File_loader;

  typedef SBL::Models::T_Name_annotator_for_atoms<>                                              Name_annotator;
  typedef SBL::Models::T_Radius_annotator_for_particles_with_annotated_name<Particle_traits::FT> Radius_annotator;
  typedef SBL::Models::T_Particle_annotator_collector<Name_annotator, Radius_annotator>          Annotations_loader;

  typedef SBL::CSB::T_Alpha_complex_of_molecular_model<Particle_traits>           Alpha_complex;
  typedef std::vector<Particle_traits::Particle_base>                             Particles_container;

  class Is_in_partner
  {
  public:
    char m_chain;
    inline Is_in_partner() : m_chain(' '){}
    inline void set_chain(char chain){this->m_chain = chain;}
    template <class ParticleHandle> bool operator()(ParticleHandle p)const{return this->m_chain == p->chain_identifier();}
  };//end class Is_in_partner
};

typedef SBL::Modules::T_Module_conjunction<Traits::File_loader, Traits::Annotations_loader>     Molecule_and_annotations_module;
typedef SBL::Modules::T_Alpha_complex_of_molecular_model_module<Traits>           Alpha_complex_module;
class File_and_alpha_complex_module : public SBL::Modules::T_Module_conjunction<Traits::File_loader, Alpha_complex_module> 
{
public:
  inline Traits::Particle_traits::Molecular_system::Model::Chains_iterator chains_begin(void)
  {return this->get_conjunction_1()->get_data().get_model(this->get_conjunction_1()->get_model_number()).chains_begin();}
  inline Traits::Particle_traits::Molecular_system::Model::Chains_iterator chains_end(void)
  {return this->get_conjunction_1()->get_data().get_model(this->get_conjunction_1()->get_model_number()).chains_end();}
};
typedef SBL::Modules::T_Buried_surface_area_without_label_module<Traits>          BSA_module;

//Joints
void set_annotated_particles(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
{
  Molecule_and_annotations_module& and_module = (Molecule_and_annotations_module&)module_in;
  Alpha_complex_module& alpha_complex_module = (Alpha_complex_module&)module_out;
  
  std::copy(and_module.get_conjunction_1()->get_data().get_model(and_module.get_conjunction_1()->get_model_number()).atoms_begin(),
	    and_module.get_conjunction_1()->get_data().get_model(and_module.get_conjunction_1()->get_model_number()).atoms_end(),
	    std::back_inserter(alpha_complex_module.get_particles()));
  
  alpha_complex_module.get_triangulation().set_added_radius(and_module.get_conjunction_1()->get_radius_of_water_probe());    

  for(unsigned i = 0; i < alpha_complex_module.get_particles().size(); i++)
    (*and_module.get_conjunction_2())(alpha_complex_module.get_particles()[i]);
}

class Set_chain_for_BSA : 
  public SBL::Models::T_Chains_loop_specifier<File_and_alpha_complex_module>
{
public:
  inline void update_module(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
  {
    File_and_alpha_complex_module& and_module = (File_and_alpha_complex_module&)module_in;
    BSA_module&  bsa_module  = (BSA_module&)module_out;
    bsa_module.get_is_in_partner().set_chain(this->get_chain());
    bsa_module.get_alpha_complex() = &and_module.get_conjunction_2()->get_alpha_complex();
  }
};//end class Set_chain_for_BSA

int main(int argc, char *argv[]){

  SBL::Modules::Module_based_workflow workflow;
  SBL::Modules::Module_based_workflow::Vertex file_loader = workflow.register_loader<Traits::File_loader>("File Loader");
  SBL::Modules::Module_based_workflow::Vertex annotations_loader = workflow.register_loader<Traits::Annotations_loader>("Annotations Loader");
  SBL::Modules::Module_based_workflow::Vertex file_and_annotations = workflow.make_conjunction<Traits::File_loader, Traits::Annotations_loader>(file_loader, annotations_loader);

  SBL::Modules::Module_based_workflow::Vertex alpha_complex_module = workflow.register_module<Alpha_complex_module>("Alpha Complex");
  workflow.make_module_flow(file_and_annotations, alpha_complex_module, &set_annotated_particles, "annotated particles");

  SBL::Modules::Module_based_workflow::Vertex file_and_alpha_complex = workflow.make_conjunction<Traits::File_loader, Alpha_complex_module>(file_loader, alpha_complex_module);

  SBL::Modules::Module_based_workflow::Vertex bsa_module = workflow.register_module<BSA_module>("BSA");  
  workflow.make_module_flow(file_and_alpha_complex, bsa_module, Set_chain_for_BSA(), "alpha-complex and chain identifiers");
  
  workflow.set_end_module(bsa_module);
  
  workflow.parse_command_line(argc, argv);
  workflow.start();

  return 0;
}

