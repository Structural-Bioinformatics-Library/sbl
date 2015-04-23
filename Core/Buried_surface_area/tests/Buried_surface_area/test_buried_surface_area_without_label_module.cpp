#include <iostream>

//Load a PDB file
#include <SBL/Models/PDB_file_loader.hpp>
//Particles definition: a simple atom
#include <SBL/Models/Atom_with_flat_info_and_annotations_traits.hpp>

//Annotations as radius
#include <SBL/Models/Particle_annotator_collector.hpp>
#include <SBL/Models/Radius_annotator_for_particles_with_annotated_name.hpp>
#include <SBL/Models/Name_annotator_for_atoms.hpp>

//Alpha-complex
#include <SBL/CSB/Alpha_complex_of_molecular_model.hpp>

//Modules
#include <SBL/Modules/Alpha_complex_of_molecular_model_module.hpp>
#include <SBL/Modules/Buried_surface_area_without_label_module.hpp>
#include <SBL/Modules/Modules_collection.hpp>
#include <SBL/Modules/Module_based_workflow.hpp>

//Traits and Modules
class Traits
{
public:
  typedef SBL::Models::Atom_with_flat_info_and_annotations_traits_epick                   Particle_traits;
  typedef SBL::Models::T_PDB_file_loader<Particle_traits::Molecular_system>       Molecular_geometry_loader;

  typedef SBL::Models::T_Name_annotator_for_atoms<>                                              Name_annotator;
  typedef SBL::Models::T_Radius_annotator_for_particles_with_annotated_name<Particle_traits::FT> Radius_annotator;
  typedef SBL::Models::T_Particle_annotator_collector<Name_annotator, Radius_annotator>          Annotations_loader;

  typedef SBL::CSB::T_Alpha_complex_of_molecular_model<Particle_traits>           Alpha_complex;
  typedef std::vector<Particle_traits::Particle_type>                             Particles_container;

  class Is_in_partner
  {
  public:
    char m_chain;
    inline Is_in_partner() : m_chain(' '){}
    inline void set_chain(char chain){this->m_chain = chain;}
    template <class ParticleHandle> bool operator()(ParticleHandle p)const{return this->m_chain == p->get_particle().chain_identifier();}
  };//end class Is_in_partner
};

typedef SBL::Modules::T_Alpha_complex_of_molecular_model_module<Traits>           Alpha_complex_module;
typedef SBL::Modules::T_Buried_surface_area_without_label_module<Traits>          BSA_module;


struct Individual_BSA_input
{
  char                    chain;
  Traits::Alpha_complex* alpha_complex;
};

class Set_chain_for_BSA
{
public:
  void operator()(BSA_module& bsa_module, Individual_BSA_input& individual_input)const
  {
    bsa_module.get_is_in_partner().set_chain(individual_input.chain);
    bsa_module.get_alpha_complex() = individual_input.alpha_complex;
  }
};//end class Set_chain_for_BSA


typedef SBL::Modules::T_Modules_collection<BSA_module, Set_chain_for_BSA> BSA_modules_collection;

void set_input_for_BSA_modules(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
{
  Alpha_complex_module& alpha_complex_module = (Alpha_complex_module&)module_in;
  BSA_modules_collection& bsa_modules = (BSA_modules_collection&)module_out;

  std::vector<Individual_BSA_input> inputs;

  //for each chain, create an input
  std::set<char> chains;
  for(unsigned i = 0; i < alpha_complex_module.get_particles()->size(); i++)
    chains.insert((*alpha_complex_module.get_particles())[i].chain_identifier());

  for(std::set<char>::const_iterator it = chains.begin(); it != chains.end(); it++)
    {
      inputs.push_back(Individual_BSA_input());
      inputs.back().alpha_complex = &alpha_complex_module.get_alpha_complex();
      inputs.back().chain = *it;
    }

  bsa_modules.set_individual_inputs(inputs.begin(), inputs.end());
}

int main(int argc, char *argv[]){

  SBL::Modules::Module_based_workflow workflow;
  Traits::Annotations_loader* annotator = workflow.register_loader<Traits::Annotations_loader>("Annotations Loader");
  Traits::Molecular_geometry_loader* molecule_loader = workflow.register_loader<Traits::Molecular_geometry_loader>("Molecule File Loader");

  SBL::Modules::Module_based_workflow::Vertex alpha_complex_vertex = workflow.register_module<Alpha_complex_module>("Alpha Complex");
  workflow.set_start_module(alpha_complex_vertex);

  SBL::Modules::Module_based_workflow::Vertex bsa_vertex = workflow.register_module<BSA_module>("BSA");  
  workflow.make_module_flow(alpha_complex_vertex, bsa_vertex, &set_input_for_BSA_modules, "alpha-complex and chain identifiers");
  
  workflow.set_end_module(bsa_vertex);
  
  workflow.parse_command_line(argc, argv);
  workflow.load();

  Alpha_complex_module& alpha_complex_module = (Alpha_complex_module&)workflow.get_module(alpha_complex_vertex);
  alpha_complex_module.get_particles() = new Alpha_complex_module::Particles_container();
  std::copy(molecule_loader->get_data().get_model(molecule_loader->get_model_number()).atoms_begin(),
	    molecule_loader->get_data().get_model(molecule_loader->get_model_number()).atoms_end(),
	    std::back_inserter(*alpha_complex_module.get_particles()));
  for(unsigned i = 0; i < alpha_complex_module.get_particles()->size(); i++)
    (*annotator)((*alpha_complex_module.get_particles())[i]); 

  workflow.start();

  return 0;
}

