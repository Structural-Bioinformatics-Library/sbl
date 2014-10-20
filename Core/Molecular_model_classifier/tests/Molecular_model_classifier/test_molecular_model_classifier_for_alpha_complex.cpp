#include <iostream>

//Representation of the atoms, with attached system's label
#include <SBL/Models/Default_annotated_atom_traits.hpp>

//Load a PDB file
#include <SBL/Models/PDB_file_loader.hpp>

//Annotations as radius
#include <SBL/Models/Particle_annotator_collector.hpp>
#include <SBL/Models/Radius_annotator_for_particles_with_annotated_name.hpp>
#include <SBL/Models/Name_annotator_for_atoms.hpp>

#include <SBL/CSB/Alpha_complex_of_molecular_model.hpp>
#include <SBL/CSB/Molecular_model_classifier_for_alpha_complex.hpp>

typedef SBL::Models::Default_annotated_atom_with_epick_traits                  Particle_traits;
typedef SBL::Models::T_PDB_file_loader<Particle_traits::Molecular_system>      PDB_file_loader;
typedef SBL::Models::T_Name_annotator_for_atoms<>                                              Name_annotator;
typedef SBL::Models::T_Radius_annotator_for_particles_with_annotated_name<Particle_traits::FT> Radius_annotator;
typedef SBL::Models::T_Particle_annotator_collector<Name_annotator, Radius_annotator>          Annotations_loader;
typedef SBL::CSB::T_Alpha_complex_of_molecular_model<Particle_traits>          Alpha_complex;
typedef Alpha_complex::Triangulation_of_molecular_model                        Triangulation;
typedef SBL::CSB::T_Molecular_model_classifier_for_alpha_complex<Alpha_complex>Model_classifier;

int main(int argc, char *argv[])
{

  if(argc < 2) return -1;
  
  PDB_file_loader loader;
  loader.set_loaded_water(true);
  loader.add_input_file_name(argv[1]);
  loader.load(true, std::cout);

  //Annotates the loaded atoms.
  Annotations_loader annotator;
  std::vector<Particle_traits::Particle_base> atoms(loader.get_data().get_model(loader.get_model_number()).atoms_begin(),
						    loader.get_data().get_model(loader.get_model_number()).atoms_end());
  for(unsigned i = 0; i < atoms.size(); i++)
    annotator(atoms[i]);

  //Construct the alpha-complex from the atoms in the first molecular
  //system, with an expanded radius of 1.4 A, corresponding to the
  //Solvent Accessible Surface model.
  Triangulation T;
  T.set_added_radius(loader.get_radius_of_water_probe());
  T.insert(atoms.begin(), atoms.end());
  Alpha_complex    A(T);
  Model_classifier model_classifier(A);

  std::list<Model_classifier::Particle_handle> particles;
  model_classifier.get_particles(std::back_inserter(particles));
  std::list<boost::tuple<Model_classifier::Particle_handle, Model_classifier::Particle_handle> > contacts;
  model_classifier.get_contacts_order_2(std::back_inserter(contacts));
  std::cout << "Number of (particles, contacts) in molecule: (" 
	    << particles.size() << ", " << contacts.size()  << ")" << std::endl;


  return 0;
}
