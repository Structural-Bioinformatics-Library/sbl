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

typedef SBL::Models::AB_label_traits                                           Partner_label_traits;
typedef SBL::Models::Water_label_traits                                        Mediator_label_traits;
typedef SBL::Models::Extra_label_traits                                        Extra_label_traits;
    
typedef SBL::Models::T_Atom_with_flat_info_and_annotations_traits<>            Particle_traits_base;
typedef SBL::Models::T_Particle_with_system_label_traits<Particle_traits_base,
							 Partner_label_traits,
							 Mediator_label_traits,
							 Extra_label_traits>   Particle_traits;

typedef SBL::IO::T_Molecular_system_loader<Particle_traits::Molecular_system>  Molecular_system_loader;
typedef Particle_traits::Annotator_default                                     Particle_annotator;

typedef SBL::CSB::T_Molecular_structure_classifier<Particle_traits>            Molecular_structure_classifier;
typedef Molecular_structure_classifier::Molecular_model                        Alpha_complex;
typedef Alpha_complex::Triangulation_of_molecular_model                        Triangulation;
typedef SBL::CSB::T_Molecular_interfaces_builder<Particle_traits>              Interfaces_builder;

typedef Interfaces_builder::Bicolor_interface                                  Bicolor_interface;
typedef Interfaces_builder::Mediated_interface                                 Mediated_interface;
typedef Interfaces_builder::Tricolor_interface                                 Tricolor_interface;

int main(int argc, char *argv[])
{
  if(argc < 4)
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

  Molecular_system_loader::Molecular_system::Model& model = (ms->models().begin())->second;

  //Annotates the loaded atoms (default radii + 1.4 A from SAS model).
  Particle_annotator annotator;
  annotator.load(true, std::cout);
  std::vector<Particle_traits::Particle_type> atoms(model.atoms_begin(),
						    model.atoms_end());

  //Constructs the alpha-complex from the atoms in the first molecular system.
  Triangulation T(atoms.begin(), atoms.end());
  Alpha_complex A(T);

  Partner_label_traits::Primitive_label_classifier  partner_classifier;
  partner_classifier.add_partner(argv[2]);
  partner_classifier.add_partner(argv[3]); 
  Mediator_label_traits::Primitive_label_classifier mediator_classifier;
  Extra_label_traits::Primitive_label_classifier    extra_classifier;

  Molecular_structure_classifier structure_classifier(A, partner_classifier, mediator_classifier, extra_classifier);
  Interfaces_builder   interfaces_builder(structure_classifier);
  
  Bicolor_interface bicolor = 
    interfaces_builder.get_bicolor_interface(Partner_label_traits::A_LABEL, Partner_label_traits::B_LABEL);
  Mediated_interface mediated =
    interfaces_builder.get_mediated_interface(Partner_label_traits::A_LABEL, Partner_label_traits::B_LABEL, Mediator_label_traits::W_LABEL);
  Tricolor_interface tricolor = 
    interfaces_builder.get_tricolor_interface(Partner_label_traits::A_LABEL, Partner_label_traits::B_LABEL, Mediator_label_traits::W_LABEL);
  std::cout << "Number of (connected components, particles, contacts) in AB: (" 
	    << bicolor.get_number_of_connected_components() << ", " 
	    << bicolor.get_number_of_particles() << ", " 
	    << bicolor.get_number_of_contacts() << ")" << std::endl;
  std::cout << "Number of (connected components, particles, contacts) in AW-BW: (" 
	    << mediated.get_number_of_connected_components() << ", " 
	    << mediated.get_number_of_particles() << ", " 
	    << mediated.get_number_of_contacts() << ")" << std::endl;
  std::cout << "Number of (connected components, particles, contacts) in ABW: (" 
	    << tricolor.get_number_of_connected_components() << ", " 
	    << tricolor.get_number_of_particles() << ", " 
	    << tricolor.get_number_of_contacts() << ")" << std::endl;


  return 0;
}
