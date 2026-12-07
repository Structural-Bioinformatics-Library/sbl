#include <iostream>

#include <SBL/Modules/Tertiary_quaternary_structure_annotator_module.hpp>
#include <SBL/Models/Atom_with_hierarchical_info_and_annotations_traits.hpp>
#include <SBL/Models/Chain_label_traits.hpp>

#include <SBL/IO/Molecular_system_loader.hpp>

struct Traits
{
  typedef SBL::Models::T_Atom_with_hierarchical_info_and_annotations_traits<>  Particle_traits;
  typedef SBL::Models::T_Chain_label_traits<>                                  Label_traits;
};

typedef SBL::Modules::T_Tertiary_quaternary_structure_annotator_module<Traits>  TQSA_module;

typedef SBL::IO::T_Molecular_system_loader<Traits::Particle_traits::Molecular_system>       Molecular_system_loader;

int main(int argc, char *argv[]){
  if(argc < 2)
      return -1;
  
  //Loads a PDB file.
  Molecular_system_loader loader;
  loader.set_loaded_file_paths({argv[1]});
  bool b = loader.load(true, std::cout);

  if(!b) {return -1;}

  if(loader.get_molecular_systems().size() < 1) {return -1;}

  std::shared_ptr<Molecular_system_loader::Molecular_system> ms = loader.get_molecular_systems()[0];

  if(ms->models().size() < 1) {return -1;}

  Molecular_system_loader::Molecular_system::Model& model = *(ms->models().begin());

  TQSA_module module;
  module.get_molecular_model() = &model;
  module.run(3, std::cout);
  module.statistics(std::cout);
  module.report("example_");
  return 0;
}

