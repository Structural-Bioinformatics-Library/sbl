#include <SBL/CSB/Tertiary_quaternary_structure_annotator.hpp>
#include <SBL/Models/Atom_with_hierarchical_info_and_annotations_traits.hpp>
#include <SBL/Models/Chain_label_traits.hpp>

#include <SBL/Models/PDB_file_loader.hpp>
#include <iostream>

typedef SBL::Models::T_Atom_with_hierarchical_info_and_annotations_traits<>        Particle_traits;
typedef SBL::Models::T_Chain_label_traits<>                               Label_traits;


typedef SBL::CSB::T_Tertiary_quaternary_structure_annotator<Particle_traits, Label_traits>      Annotator;
typedef Annotator::Interfaces_graph                                                             Interfaces_graph;


typedef SBL::Models::T_PDB_file_loader<Particle_traits::Molecular_system>  Molecular_geometry_loader;

int main(int argc, char *argv[]){
  if(argc < 2)
      return -1;
  
  //Loads a PDB file.
  Molecular_geometry_loader loader;
  loader.set_loaded_water(false);
  loader.add_input_file_name(argv[1]);
  loader.load(true, std::cout);

  Annotator annotator;
  Interfaces_graph G = annotator(loader.get_geometric_model());
  std::ofstream out("interfaces.dot");
  Annotator::print(G, out);
  out.close();

  return 0;
}

