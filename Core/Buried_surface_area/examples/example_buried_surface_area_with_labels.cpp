#include <SBL/Models/Atom_with_flat_info_and_annotations_traits.hpp>
#include <SBL/Models/Chain_label_traits.hpp>
#include <SBL/Models/Particle_with_system_label_traits.hpp>

#include <SBL/IO/Molecular_system_loader.h>

#include <SBL/CSB/Buried_surface_area.hpp>
#include <iostream>

#include <SBL/CSB/Buried_surface_area_particle_visitor.hpp>

typedef SBL::Models::T_Atom_with_flat_info_and_annotations_traits<>                       Particle_traits_base;
typedef SBL::Models::T_Particle_with_system_label_traits<Particle_traits_base, 
    SBL::Models::Chain_label_traits,
    SBL::Models::No_label_traits,
    SBL::Models::Extra_label_traits>                                                      Particle_traits;
typedef SBL::IO::T_Molecular_system_loader<Particle_traits::Molecular_system>  Molecular_system_loader;
typedef Particle_traits::Annotator_default                                                Particle_annotator;
typedef SBL::CSB::T_BSA_record_atomic<SBL::Models::Chain_label_traits,
    Particle_traits_base::Particle_type>                                                  Particle_BSA_record;
typedef SBL::CSB::T_Buried_surface_area_with_labels<Particle_traits, Particle_BSA_record> Buried_surface_area;
typedef Buried_surface_area::Alpha_complex                                                Alpha_complex;
typedef Alpha_complex::Triangulation                                                      Triangulation;

int main(int argc, char *argv[]){
  if(argc < 2)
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

  Molecular_system_loader::Molecular_system *ms = loader.get_molecular_systems()[0];

  if(ms->models().size() < 1) {
    return -1;
  }

  Molecular_system_loader::Molecular_system::Model model = ms->get_model(1);

  //Annotates the loaded atoms (default radii + 1.4 A from SAS model).
  Particle_annotator annotator;
  annotator.load(true, std::cout);
  std::vector<Particle_traits::Particle_type> atoms(model.atoms_begin(), model.atoms_end());
  for(unsigned i = 0; i < atoms.size(); i++)
    annotator(atoms[i]);

  //Builds the alpha-complex of the loaded atoms.
  Triangulation T(atoms.begin(), atoms.end());
  Alpha_complex A(T);

  //Attribute a label to all particles.
  SBL::Models::Chain_label_traits::Primitive_label_classifier chain_label_classifier;
  SBL::Models::No_label_traits::Primitive_label_classifier    no_label_classifier;
  SBL::Models::Extra_label_traits::Primitive_label_classifier extra_label_classifier;
  for(Alpha_complex::Finite_vertices_iterator it = A.finite_vertices_begin(); it != A.finite_vertices_end(); it++)
    it->get_particle().set_system_label(chain_label_classifier, no_label_classifier, extra_label_classifier);

  //Compute BSA  
  Buried_surface_area bsa(A);

  //Iterating over the primitive labels corresponding to the chains
  for(unsigned i = 1; i <= SBL::Models::Chain_label_traits::get_number_of_primitive_labels(); i++)
    std::cout << SBL::Models::Chain_label_traits::to_string(i) << ": " << bsa(i) << std::endl;
    
  return 0;
}

