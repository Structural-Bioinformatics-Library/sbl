#include <iostream>

#include <SBL/CSB/Alpha_complex_of_molecular_model.hpp>
#include <SBL/CSB/Molecular_geometric_model_classifier_for_alpha_complex.hpp>

#include <SBL/IO/Molecular_system_loader.hpp>

//There are two partners (A and B), one mediator (water) and no extra
//label.
#include <SBL/Models/AB_label_traits.hpp>
#include <SBL/Models/Water_label_traits.hpp>

//Representation of the atoms, with attached system's label
#include <SBL/Models/Atom_with_flat_info_and_annotations_traits.hpp>

typedef SBL::Models::T_Atom_with_flat_info_and_annotations_traits<> Particle_traits;
typedef Particle_traits::Annotator_default                                                Particle_annotator;
typedef SBL::CSB::T_Alpha_complex_of_molecular_model<Particle_traits>                     Alpha_complex;
typedef Alpha_complex::Triangulation_of_molecular_model                                   Triangulation;
typedef SBL::CSB::T_Molecular_geometric_model_classifier_for_alpha_complex<Alpha_complex> Model_classifier;

typedef SBL::IO::T_Molecular_system_loader<Particle_traits::Molecular_system> Molecular_system_loader;


int main(int argc, char *argv[])
{
  if (argc < 4) {
    return -1;
  }
  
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

  Molecular_system_loader::Molecular_system::Model& model = ms->get_model(1);

  //Annotates the loaded atoms (default radii + 1.4 A from SAS model).
  Particle_annotator annotator;
  annotator.load(true, std::cout);
  std::vector<Particle_traits::Particle_type> atoms(model.atoms_begin(), model.atoms_end());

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
