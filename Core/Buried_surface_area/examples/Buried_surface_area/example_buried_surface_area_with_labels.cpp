#include <iostream>

//Load a PDB file
#include <SBL/Models/PDB_file_loader.hpp>
//Particles definition: a simple atom
#include <SBL/Models/Default_annotated_atom_traits.hpp>
//Make one label per chain
#include <SBL/Models/Chain_label_traits.hpp>
//Adding Labels
#include <SBL/Models/Particle_with_system_label_traits.hpp>

//Annotations as radius
#include <SBL/Models/Particle_annotator_collector.hpp>
#include <SBL/Models/Radius_annotator_for_particles_with_annotated_name.hpp>
#include <SBL/Models/Name_annotator_for_atoms.hpp>

//BSA engine
#include <SBL/CSB/Buried_surface_area.hpp>

typedef SBL::Models::Default_annotated_atom_with_epick_traits                             Particle_traits_base;
typedef SBL::Models::T_Particle_with_system_label_traits<Particle_traits_base, 
							 SBL::Models::Chain_label_traits,
							 SBL::Models::No_label_traits,
							 SBL::Models::Extra_label_traits> Particle_traits;
typedef SBL::Models::T_PDB_file_loader<Particle_traits::Molecular_system>                 PDB_file_loader;

typedef SBL::Models::T_Name_annotator_for_atoms<>                                              Name_annotator;
typedef SBL::Models::T_Radius_annotator_for_particles_with_annotated_name<Particle_traits::FT> Radius_annotator;
typedef SBL::Models::T_Particle_annotator_collector<Name_annotator, Radius_annotator>          Annotations_loader;

typedef SBL::CSB::T_Buried_surface_area_with_labels<Particle_traits>                      Buried_surface_area;
typedef Buried_surface_area::Alpha_complex                                                Alpha_complex;
typedef Alpha_complex::Triangulation                                                      Triangulation;

int main(int argc, char *argv[]){

  //Input is a PDB file.
  if(argc < 2)
      return -1;
  
  PDB_file_loader loader;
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
  Alpha_complex A(T);

  //Attribute a label to all particles.
  SBL::Models::Chain_label_traits::Primitive_label_classifier chain_label_classifier;
  SBL::Models::No_label_traits::Primitive_label_classifier    no_label_classifier;
  SBL::Models::Extra_label_traits::Primitive_label_classifier extra_label_classifier;
  for(Alpha_complex::Finite_vertices_iterator it = A.finite_vertices_begin(); it != A.finite_vertices_end(); it++)
    it->set_system_label(chain_label_classifier, no_label_classifier, extra_label_classifier);

  //Compute BSA  
  Buried_surface_area bsa(A);

  //Iterating over the primitive labels corresponding to the chains
  for(unsigned i = 1; i <= SBL::Models::Chain_label_traits::get_number_of_primitive_labels(); i++)
    std::cout << SBL::Models::Chain_label_traits::to_string(i) << ": " << bsa(i) << std::endl;
    
  return 0;
}

