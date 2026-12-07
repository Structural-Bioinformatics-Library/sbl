#include <iostream>

//There are two partners (A and B), one mediator (water) and no extra
//label.
#include <SBL/Models/AB_label_traits.hpp>
#include <SBL/Models/Water_label_traits.hpp>

//Representation of the atoms, with attached system's label
#include <SBL/Models/Atom_with_flat_info_and_annotations_traits.hpp>
#include <SBL/Models/Particle_with_system_label_traits.hpp>

//Load a PDB file
#include <SBL/IO/Molecular_system_loader.hpp>

#include <SBL/CSB/Molecular_structure_classifier.hpp>
#include <SBL/CSB/Molecular_interfaces_builder.hpp>
#include <SBL/IO/Primitive_labels_loader.hpp>

//Module
#include <SBL/Modules/Molecular_interfaces_module.hpp>

typedef SBL::Models::AB_label_traits                                           Partner_label_traits;
typedef SBL::Models::Water_label_traits                                        Mediator_label_traits;
typedef SBL::Models::Extra_label_traits                                        Extra_label_traits;
    
typedef SBL::Models::T_Atom_with_flat_info_and_annotations_traits<>            Particle_traits_base;
typedef SBL::Models::T_Particle_with_system_label_traits<Particle_traits_base,
							 Partner_label_traits,
							 Mediator_label_traits,
							 Extra_label_traits>   Particle_traits;

typedef SBL::IO::T_Primitive_labels_loader<Partner_label_traits,
					   Mediator_label_traits,
					   Extra_label_traits>                 Primitive_labels_loader;
typedef SBL::IO::T_Molecular_system_loader<Particle_traits::Molecular_system>  Molecular_system_loader;
typedef Particle_traits::Annotator_default                                     Particle_annotator;

//Module Traits
class Module_traits
{
public:

  typedef SBL::CSB::T_Molecular_interfaces_builder<Particle_traits>            Molecular_interfaces_builder;
  typedef Molecular_interfaces_builder::Molecular_structure_classifier         Molecular_structure_classifier;
  typedef Molecular_structure_classifier::Molecular_model                      Alpha_complex;
  typedef Alpha_complex::Triangulation_of_molecular_model                      Triangulation;

};
typedef SBL::Modules::T_Molecular_interfaces_module<Module_traits>             Interfaces_module;

int main(int argc, char *argv[])
{
  if (argc < 4) {
    return -1;
  }

  //Loads the user-defined specifications for labels
  Primitive_labels_loader labels_loader;
  labels_loader.get_partner_classifier().add_partner(argv[2]);
  labels_loader.get_partner_classifier().add_partner(argv[3]);
  labels_loader.load(true, std::cout);
  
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

  Molecular_system_loader::Molecular_system::Model& model = (ms->models().begin())->second;

  //Annotates the loaded atoms (default radii + 1.4 A from SAS model).
  Particle_annotator annotator;
  annotator.load(true, std::cout);
  std::vector<Particle_traits::Particle_type> atoms(model.atoms_begin(),
						    model.atoms_end());

  //Constructs the alpha-complex from the atoms in the first molecular system, and builds the classifier.
  Module_traits::Triangulation T(atoms.begin(), atoms.end());
  Module_traits::Alpha_complex A(T);
  Module_traits::Molecular_structure_classifier structure_classifier(A, labels_loader.get_partner_classifier(), labels_loader.get_mediator_classifier(), labels_loader.get_extra_classifier());
  
  //Runs the interfaces builder module ands dump statistics.
  Interfaces_module interfaces_module;
  interfaces_module.get_structure_classifier() = &structure_classifier;
  interfaces_module.run(true, std::cout);
  interfaces_module.statistics(std::cout);
}
