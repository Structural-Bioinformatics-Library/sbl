#include <SBL/Modules/Tertiary_quaternary_structure_annotator_module.hpp>
#include <SBL/Models/Atom_with_hierarchical_info_and_annotations_traits.hpp>
#include <SBL/Models/Chain_label_traits.hpp>

#include <SBL/Models/PDB_file_loader.hpp>
#include <iostream>

struct Traits
{
  typedef SBL::Models::T_Atom_with_hierarchical_info_and_annotations_traits<>  Particle_traits;
  typedef SBL::Models::T_Chain_label_traits<>                                  Label_traits;
};

typedef SBL::Modules::T_Tertiary_quaternary_structure_annotator_module<Traits>  TQSA_module;

typedef SBL::Models::T_PDB_file_loader<Traits::Particle_traits::Molecular_system>       Molecular_geometry_loader;

int main(int argc, char *argv[]){
  if(argc < 2)
      return -1;
  
  //Loads a PDB file.
  Molecular_geometry_loader loader;
  loader.add_input_file_name(argv[1]);
  loader.load(true, std::cout);

  TQSA_module module;
  module.get_molecular_model() = &loader.get_geometric_model();
  module.run(3, std::cout);
  module.statistics(std::cout);
  module.report("example_");
  return 0;
}

