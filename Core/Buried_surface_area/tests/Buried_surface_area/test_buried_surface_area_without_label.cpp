#include <iostream>

//Load a PDB file
#include <SBL/Models/PDB_file_loader.hpp>

//Annotations as radius
#include <SBL/Models/Particle_annotator_collector.hpp>
#include <SBL/Models/Radius_annotator_for_particles_with_annotated_name.hpp>
#include <SBL/Models/Name_annotator_for_atoms.hpp>

//Particles definition: a simple atom
#include <SBL/Models/Atom_with_flat_info_and_annotations_traits.hpp>
//BSA engine
#include <SBL/CSB/Buried_surface_area.hpp>

typedef SBL::Models::Atom_with_flat_info_and_annotations_traits_epick                                  Particle_traits;
typedef SBL::Models::T_PDB_file_loader<Particle_traits::Molecular_system>                 PDB_file_loader;
typedef SBL::Models::T_Name_annotator_for_atoms<>                                              Name_annotator;
typedef SBL::Models::T_Radius_annotator_for_particles_with_annotated_name<Particle_traits::FT> Radius_annotator;
typedef SBL::Models::T_Particle_annotator_collector<Name_annotator, Radius_annotator>          Annotations_loader;
typedef SBL::CSB::T_Buried_surface_area_without_label<Particle_traits>                    Buried_surface_area;
typedef Buried_surface_area::Alpha_complex                                                Alpha_complex;
typedef Alpha_complex::Triangulation                                                      Triangulation;

class Is_in_chain_A{
public:
  template <class Particle> bool operator()(Particle& p)const{return (p->get_particle().chain_identifier() == 'A');}
};

class Is_in_chain_B{
public:
  template <class Particle> bool operator()(Particle& p)const{return (p->get_particle().chain_identifier() == 'B');}
}; 

class Is_in_chain_C{
public:
  template <class Particle> bool operator()(Particle& p)const{return (p->get_particle().chain_identifier() == 'C');}
}; 

int main(int argc, char *argv[]){

  //Input is a PDB file.
  if(argc < 2)
      return -1;
  
  PDB_file_loader loader;
  loader.add_input_file_name(argv[1]);
  loader.load(true, std::cout);

  //Annotates the loaded atoms.
  Annotations_loader annotator;
  std::vector<Particle_traits::Particle_type> atoms(loader.get_data().get_model(loader.get_model_number()).atoms_begin(),
						    loader.get_data().get_model(loader.get_model_number()).atoms_end());
  for(unsigned i = 0; i < atoms.size(); i++)
    annotator(atoms[i]);

  //Construct the alpha-complex from the atoms in the first molecular
  //system, with an expanded radius of 1.4 A, corresponding to the
  //Solvent Accessible Surface model.
  Triangulation T;
  T.insert(atoms.begin(), atoms.end());
  Alpha_complex A(T);

  //Compute BSA  
  Buried_surface_area bsa(A);

  //Computing the BSA of the three partners.
  std::cout << "A: " << bsa(Is_in_chain_A()) << std::endl;
  std::cout << "B: " << bsa(Is_in_chain_B()) << std::endl;
  std::cout << "C: " << bsa(Is_in_chain_C()) << std::endl;
    
  return 0;
}

