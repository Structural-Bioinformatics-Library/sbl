#include <iostream>

//There are two partners (A and B), one mediator (water) and no extra
//label.
#include <SBL/Models/AB_label_traits.hpp>
#include <SBL/Models/Water_label_traits.hpp>
#include <SBL/Models/No_label_traits.hpp>

//Representation of the atoms, with attached system's label
#include <SBL/Models/Atom_with_flat_info_traits.hpp>
#include <SBL/Models/Particle_with_system_label_traits.hpp>

//Load a PDB file
#include <SBL/Models/PDB_file_loader.hpp>

#include <SBL/CSB/Molecular_structure_classifier.hpp>

typedef SBL::Models::AB_label_traits                                           Partner_label_traits;
typedef SBL::Models::Water_label_traits                                        Mediator_label_traits;
typedef SBL::Models::No_label_traits                                           Extra_label_traits;

typedef SBL::Models::Atom_with_flat_info_traits_epick                          Particle_traits_base;
typedef SBL::Models::T_Particle_with_system_label_traits<Particle_traits_base,
							 Partner_label_traits,
							 Mediator_label_traits,
							 Extra_label_traits>   Particle_traits;

typedef SBL::Models::T_PDB_file_loader<Particle_traits::Molecular_system>      PDB_file_loader;

typedef SBL::CSB::T_Molecular_structure_classifier<Particle_traits>            Structure_classifier;
typedef Structure_classifier::Molecular_geometric_model_classifier             Model_classifier;
typedef Model_classifier::Molecular_model                                      Alpha_complex;
typedef Alpha_complex::Triangulation_of_molecular_model                        Triangulation;

int main(int argc, char *argv[])
{

  if(argc < 4) return -1;
  
  PDB_file_loader loader;
  loader.set_loaded_water(true);
  loader.add_input_file_name(argv[1]);
  loader.load(true, std::cout);

  //Construct the alpha-complex from the atoms in the first molecular system.
  Triangulation T;
  T.insert(atoms.begin(), atoms.end());
  Alpha_complex A(T);

  Partner_label_traits::Primitive_label_classifier  partner_classifier;
  partner_classifier.add_partner(argv[2]);
  partner_classifier.add_partner(argv[3]);
  Mediator_label_traits::Primitive_label_classifier mediator_classifier;
  Extra_label_traits::Primitive_label_classifier    extra_classifier;

  Model_classifier     model_classifier(A);
  Structure_classifier structure_classifier(model_classifier, partner_classifier, mediator_classifier, extra_classifier);

  std::cout << "number of particles in A: " 
	    << structure_classifier.get_number_of_particles(Partner_label_traits::A_LABEL) << std::endl;
  std::cout << "number of interface particles A with B: " 
	    << structure_classifier.get_number_of_particles_at_interface(Partner_label_traits::A_LABEL, 
									 Partner_label_traits::B_LABEL) << std::endl;
  std::cout << "number of mediated interface particles A with B: " 
	    << structure_classifier.get_number_of_particles_at_interface(Partner_label_traits::A_LABEL,
									 Partner_label_traits::B_LABEL,
									 Mediator_label_traits::W_LABEL) << std::endl;
  std::cout << "number of contacts AB: " 
	    << structure_classifier.get_number_of_contacts_at_interface(Partner_label_traits::A_LABEL,
									Partner_label_traits::B_LABEL) << std::endl;
  std::cout << "number of mediated contacts AB: " 
	    << structure_classifier.get_number_of_contacts_at_interface(Partner_label_traits::A_LABEL,
									Partner_label_traits::B_LABEL,
									Mediator_label_traits::W_LABEL) << std::endl;


  return 0;
}

