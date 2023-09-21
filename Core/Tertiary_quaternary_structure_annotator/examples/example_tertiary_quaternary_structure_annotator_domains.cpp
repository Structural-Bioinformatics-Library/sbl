#include <SBL/CSB/Tertiary_quaternary_structure_annotator.hpp>
#include <SBL/Models/Atom_with_hierarchical_info_and_annotations_traits.hpp>
#include <SBL/Models/Domain_label_traits.hpp>
#include <SBL/IO/Primitive_labels_loader.hpp>

#include <SBL/IO/Molecular_system_loader.hpp>

#include <iostream>

typedef SBL::Models::T_Atom_with_hierarchical_info_and_annotations_traits<>        Particle_traits;
typedef SBL::Models::T_Domain_label_traits<>                               Label_traits;
typedef SBL::IO::T_Primitive_labels_loader<Label_traits>                   Labels_loader;


typedef SBL::CSB::T_Tertiary_quaternary_structure_annotator<Particle_traits, Label_traits>      Annotator;
typedef Annotator::Interfaces_graph                                                             Interfaces_graph;


typedef SBL::IO::T_Molecular_system_loader<Particle_traits::Molecular_system>  Molecular_system_loader;

int main(int argc, char *argv[]){
  if(argc < 3)
      return -1;

  //Load specification file for domains
  Labels_loader labels_loader;
  labels_loader.get_partner_classifier().set_specification_file(argv[2]);
  labels_loader.load(true, std::cout);

  //Loads a PDB file.
  Molecular_system_loader loader;
  loader.set_loaded_file_paths({argv[1]});
  loader.set_loaded_water(false);
  loader.set_loaded_hetatms(false);
  bool b = loader.load(true, std::cout);

  if(!b) {return -1;}

  if(loader.get_molecular_systems().size() < 1) {return -1;}

  std::shared_ptr<Molecular_system_loader::Molecular_system> ms = loader.get_molecular_systems()[0];

  if(ms->models().size() < 1) {return -1;}

  Molecular_system_loader::Molecular_system::Model& model = (ms->models().begin())->second;

  Annotator annotator;
  Interfaces_graph G = annotator(model);
  std::ofstream out("interfaces.dot");
  Annotator::print(G, out);
  out.close();

  return 0;
}

