#include <SBL/Models/Atom_with_flat_info_and_annotations_traits.hpp>
#include <SBL/Models/PDB_file_loader.hpp>
#include <SBL/CSB/Buried_surface_area.hpp>
#include <iostream>

//Modules
#include <SBL/Modules/Alpha_complex_of_molecular_model_module.hpp>
#include <SBL/Modules/Buried_surface_area_without_label_module.hpp>

typedef SBL::Models::T_Atom_with_flat_info_and_annotations_traits<>                       Particle_traits;
typedef SBL::Models::T_PDB_file_loader<Particle_traits::Molecular_system>                 Molecular_geometry_loader;
typedef Particle_traits::Annotator_default                                                Particle_annotator;

//Module Traits
class Module_traits
{
public:

  typedef SBL::CSB::T_Buried_surface_area_without_label<Particle_traits>                    Buried_surface_area;
  
  typedef Buried_surface_area::Alpha_complex                                                Alpha_complex;
  typedef std::vector<Particle_traits::Particle_type>                                       Particles_container;

  class Is_in_partner
  {
  public:
    char m_chain;
    Is_in_partner(char chain = ' ') : m_chain(chain){}
    bool operator()(Particle_traits::Particle_type& p)const{return this->m_chain == p.chain_identifier();}
  };//end class Is_in_partner
};

//Used modules
typedef SBL::Modules::T_Alpha_complex_of_molecular_model_module<Module_traits>                Alpha_complex_module;
typedef SBL::Modules::T_Buried_surface_area_without_label_module<Module_traits>               BSA_module;

int main(int argc, char *argv[]){
  if(argc < 2)
      return -1;
  
  //Loads a PDB file.
  Molecular_geometry_loader loader;
  loader.add_input_file_name(argv[1]);
  loader.load(true, std::cout);

  //Annotates the loaded atoms (default radii + 1.4 A from SAS model).
  Particle_annotator annotator;
  annotator.load(true, std::cout);
  Module_traits::Particles_container atoms;
  for(Particle_traits::Molecular_system::Model::Atoms_iterator it = loader.get_geometric_model().get_model(loader.get_model_number()).atoms_begin();
      it != loader.get_geometric_model().get_model(loader.get_model_number()).atoms_end(); it++)
    for(unsigned i = 0; i < atoms.size(); i++)
    annotator(atoms[i]);

  //initialize and run the alpha-complex module with the loaded atoms
  Alpha_complex_module alpha_complex_module;
  alpha_complex_module.get_particles() = &atoms;
  alpha_complex_module.run(true, std::cout);
  alpha_complex_module.statistics(std::cout);

  //for each chain in the input molecule, run the BSA module:
  for(Particle_traits::Molecular_system::Model::Chains_iterator it = loader.get_geometric_model().get_model(loader.get_model_number()).chains_begin();
      it != loader.get_geometric_model().get_model(loader.get_model_number()).chains_end(); it++)
    {
      BSA_module bsa_module;
      bsa_module.get_alpha_complex() = &alpha_complex_module.get_alpha_complex();
      bsa_module.get_is_in_partner().m_chain = (*it).chain_identifier();
      bsa_module.run(true, std::cout);
      bsa_module.statistics(std::cout);
    }

  return 0;
}

