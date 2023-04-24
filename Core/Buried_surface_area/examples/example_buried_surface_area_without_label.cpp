#include <iostream>

#include <SBL/CSB/Buried_surface_area.hpp>

#include <SBL/IO/Molecular_system_loader.h>

#include <SBL/Models/Atom_with_flat_info_and_annotations_traits.hpp>

typedef SBL::Models::T_Atom_with_flat_info_and_annotations_traits<>                       Particle_traits;
typedef SBL::IO::T_Molecular_system_loader<Particle_traits::Molecular_system>  Molecular_system_loader;
typedef Particle_traits::Annotator_default                                                Particle_annotator;
typedef SBL::CSB::T_Buried_surface_area_without_label<Particle_traits>                    Buried_surface_area;
typedef Buried_surface_area::Alpha_complex                                                Alpha_complex;
typedef Alpha_complex::Triangulation                                                      Triangulation;

//Predicates checking that a particle is in a partner.
struct Is_in_chain_A
{bool operator()(Particle_traits::Particle_type& p)const{return (p.chain_identifier() == 'A');}};

struct Is_in_chain_B
{bool operator()(Particle_traits::Particle_type& p)const{return (p.chain_identifier() == 'B');}}; 

struct Is_in_chain_C
{bool operator()(Particle_traits::Particle_type& p)const{return (p.chain_identifier() == 'C');}};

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

  Molecular_system_loader::Molecular_system::Model& model = ms->get_model(1);

  //Annotates the loaded atoms (default radii + 1.4 A from SAS model).
  Particle_annotator annotator;
  annotator.load(true, std::cout);
  std::vector<Particle_traits::Particle_type> atoms(model.atoms_begin(), model.atoms_end());
  for(unsigned i = 0; i < atoms.size(); i++)
    annotator(atoms[i]);

  //Builds the alpha-complex of the loaded atoms.
  Triangulation T(atoms.begin(), atoms.end());
  Alpha_complex A(T);

  //Compute BSA  
  Buried_surface_area bsa(A);

  //Computing the BSA of the three partners.
  std::cout << "A: " << bsa(Is_in_chain_A()) << std::endl;
  std::cout << "B: " << bsa(Is_in_chain_B()) << std::endl;
  std::cout << "C: " << bsa(Is_in_chain_C()) << std::endl;
    
  return 0;
}

