#include <SBL/CSB/Alpha_complex_of_molecular_model.hpp>

#include <SBL/Models/Atom_with_hierarchical_info_and_annotations_traits.hpp>

#include <SBL/IO/Molecular_system_loader.hpp>

#include <iostream>

//Module
#include <SBL/Modules/Alpha_complex_of_molecular_model_module.hpp>

//Traits class defining the particle types
typedef SBL::Models::T_Atom_with_hierarchical_info_and_annotations_traits<>               Particle_traits;
typedef Particle_traits::Annotator_default                                                Particle_annotator;
typedef SBL::IO::T_Molecular_system_loader<Particle_traits::Molecular_system>  Molecular_system_loader;

//Module Traits
class Module_traits
{
public:

  //Requirements of the alpha-complex module
  typedef SBL::CSB::T_Alpha_complex_of_molecular_model<Particle_traits>                  Alpha_complex;

  class Particles_container
  {
  public:
    //iteration over atoms of the input model
    Particle_traits::Molecular_system::Model* model;
    Particle_traits::Molecular_system::Model::Atoms_iterator begin(void){return this->model->atoms_begin();}
    Particle_traits::Molecular_system::Model::Atoms_iterator end(void){return this->model->atoms_end();}
  };//end class Particles_container
};

//Alpha-complex module
typedef SBL::Modules::T_Alpha_complex_of_molecular_model_module<Module_traits>          Alpha_complex_module;

int main(int argc, char *argv[]){

  if(argc < 2)
      return -1;
  
  //Loads a PDB file.
  Molecular_system_loader loader;
  loader.set_loaded_file_paths({argv[1]});
  bool b = loader.load(true, std::cout);

  if(!b) {
    return -1;
  }

  if(loader.get_molecular_systems().size() < 1) {
    return -1;
  }

  std::shared_ptr<Molecular_system_loader::Molecular_system> ms = loader.get_molecular_systems()[0];

  if(ms->models().size() < 1) {
    return -1;
  }

  Molecular_system_loader::Molecular_system::Model& model = ms->get_model(1);

  //Annotates the loaded atoms (default radii + 1.4 A from SAS model).
  Particle_annotator annotator;
  annotator.load(true, std::cout);
  Module_traits::Particles_container atoms;
  atoms.model = &model;
  for(Particle_traits::Molecular_system::Model::Atoms_iterator it = atoms.begin(); it != atoms.end(); it++)
    annotator(*it);

  Alpha_complex_module module;

  //initialize the module with the loaded atoms
  module.get_particles() = &atoms;

  //run the module and print statistics
  module.run(true, std::cout);
  module.statistics(std::cout);

  return 0;
}

