#include <iostream>

//There are two partners (A and B), one mediator (water) and no extra
//label.
#include <SBL/Models/AB_label_traits.hpp>
#include <SBL/Models/Water_label_traits.hpp>

//Representation of the atoms, with attached system's label
#include <SBL/Models/Atom_with_flat_info_and_annotations_traits.hpp>

//Load a PDB file
#include <SBL/Models/PDB_file_loader.hpp>

#include <SBL/CSB/Alpha_complex_of_molecular_model.hpp>
#include <SBL/CSB/Molecular_geometric_model_classifier_for_alpha_complex.hpp>
    
typedef SBL::Models::T_Atom_with_flat_info_and_annotations_traits<>                       Particle_traits;
typedef SBL::Models::T_PDB_file_loader<Particle_traits::Molecular_system>                 Molecular_geometry_loader;
typedef Particle_traits::Annotator_default                                                Particle_annotator;
typedef SBL::CSB::T_Alpha_complex_of_molecular_model<Particle_traits>                     Alpha_complex;
typedef Alpha_complex::Triangulation_of_molecular_model                                   Triangulation;
typedef SBL::CSB::T_Molecular_geometric_model_classifier_for_alpha_complex<Alpha_complex> Model_classifier;

int main(int argc, char *argv[])
{
  if(argc < 4)
    return -1;
  
  //Loads a PDB file.
  Molecular_geometry_loader loader;
  loader.add_input_file_name(argv[1]);
  loader.load(true, std::cout);

  //Annotates the loaded atoms (default radii + 1.4 A from SAS model).
  Particle_annotator annotator;
  annotator.load(true, std::cout);
  std::vector<Particle_traits::Particle_type> atoms(loader.get_geometric_model().get_model(loader.get_model_number()).atoms_begin(),
						    loader.get_geometric_model().get_model(loader.get_model_number()).atoms_end());

  //Constructs the alpha-complex from the atoms in the first molecular system.
  Triangulation T(atoms.begin(), atoms.end());
  Alpha_complex A(T);
  Model_classifier model_classifier(A);

  std::list<Model_classifier::Particle_vertex_handle> particles;
  model_classifier.get_particles(std::back_inserter(particles));
  std::list<boost::tuple<Model_classifier::Particle_vertex_handle, Model_classifier::Particle_vertex_handle> > contacts;
  model_classifier.get_contacts_order_2(std::back_inserter(contacts));
  std::cout << "Number of (particles, contacts) in molecule: (" 
	    << particles.size() << ", " << contacts.size()  << ")" << std::endl;


  return 0;
}
