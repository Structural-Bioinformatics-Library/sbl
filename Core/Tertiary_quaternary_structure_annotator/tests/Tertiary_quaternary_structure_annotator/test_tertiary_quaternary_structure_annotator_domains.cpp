#include <SBL/CSB/Tertiary_quaternary_structure_annotator.hpp>
#include <SBL/Models/Atom_with_hierarchical_info_and_annotations_traits.hpp>
#include <SBL/Models/Domain_label_traits.hpp>
#include <SBL/IO/Primitive_labels_loader.hpp>

#include <SBL/Models/PDB_file_loader.hpp>
#include <iostream>

typedef SBL::Models::T_Atom_with_hierarchical_info_and_annotations_traits<>        Particle_traits;
typedef SBL::Models::T_Domain_label_traits<>                               Label_traits;
typedef SBL::IO::T_Primitive_labels_loader<Label_traits>                   Labels_loader;


typedef SBL::CSB::T_Tertiary_quaternary_structure_annotator<Particle_traits, Label_traits>      Annotator;
typedef Annotator::Interfaces_graph                                                             Interfaces_graph;


typedef SBL::Models::T_PDB_file_loader<Particle_traits::Molecular_system>  Molecular_geometry_loader;

int main(int argc, char *argv[]){
  if(argc < 3)
      return -1;

  //Load specification file for domains
  Labels_loader labels_loader;
  labels_loader.get_partner_classifier().set_specification_file(argv[2]);
  labels_loader.load(true, std::cout);
  
  //Loads a PDB file.
  Molecular_geometry_loader loader;
  loader.set_loaded_water(false);
  loader.set_loaded_hetatoms(false);
  loader.add_input_file_name(argv[1]);
  loader.load(true, std::cout);

  Annotator annotator;
  Interfaces_graph G = annotator(loader.get_geometric_model());
  std::ofstream out("interfaces.dot");
  Annotator::print(G, out);
  out.close();

  return 0;
}

