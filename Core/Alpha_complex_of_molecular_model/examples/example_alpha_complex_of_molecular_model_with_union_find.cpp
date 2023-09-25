#include <SBL/CSB/Alpha_complex_of_molecular_model.hpp>

#include <SBL/Models/Atom_with_flat_info_and_annotations_traits.hpp>

#include <SBL/CADS/Union_find.hpp>

#include <SBL/IO/Molecular_system_loader.hpp>

#include <iostream>

//Defines a particle type that is also a union-find vertex.
class Particle_traits : public SBL::Models::T_Atom_with_flat_info_and_annotations_traits<>
{
public:
  typedef SBL::CADS::T_Union_find_specializes<SBL::Models::T_Atom_with_flat_info_and_annotations_traits<>::Particle_type> Union_find;
  typedef Union_find::Vertex                                       Particle_type;
};//end class Particle_traits

typedef SBL::IO::T_Molecular_system_loader<Particle_traits::Molecular_system>  Molecular_system_loader;
typedef Particle_traits::Annotator_default                                 Particle_annotator;
typedef SBL::CSB::T_Alpha_complex_of_molecular_model<Particle_traits>      Alpha_complex;
typedef Alpha_complex::Triangulation                                       Triangulation;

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

  std::shared_ptr<Molecular_system_loader::Molecular_system> ms = loader.get_molecular_systems()[0];

  if(ms->models().size() < 1) {
    return -1;
  }

  Molecular_system_loader::Molecular_system::Model model = ms->get_model(1);

  //Annotates the loaded atoms (default radii + 1.4 A from SAS model).
  Particle_annotator annotator;
  annotator.load(true, std::cout);
  std::list<Particle_traits::Particle_type> atoms;
  for(Particle_traits::Molecular_system::Model::Atoms_iterator 
	it = model.atoms_begin();
      it != model.atoms_end(); it++)
    {
      atoms.push_back(Particle_traits::Particle_type());
      atoms.back().build(*it);
      annotator(atoms.back());
    }

  //Builds the alpha-complex of the loaded atoms.
  Triangulation T(atoms.begin(), atoms.end());
  Alpha_complex A(T);

  //Computes the number of connected components in the model
  Particle_traits::Union_find uf;
  for(Alpha_complex::Finite_vertices_iterator it = A.finite_vertices_begin(); it != A.finite_vertices_end(); it++)
    uf.make_set(&(*it).get_particle());

  for(Alpha_complex::Finite_edges_iterator it = A.finite_edges_begin(); it != A.finite_edges_end(); it++)
    if(A.classify(*it) != Alpha_complex::EXTERIOR)
      uf.union_sets(&(*it).first->vertex((*it).second)->get_particle(), &(*it).first->vertex((*it).third)->get_particle());

  std::cout << "number of connected components: " << uf.get_number_of_independent_sets() << std::endl;

  return 0;
}

