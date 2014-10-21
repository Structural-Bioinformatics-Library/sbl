#include <iostream>

//Load a PDB file
#include <SBL/Models/PDB_file_loader.hpp>

//Annotations as radius
#include <SBL/Models/Particle_annotator_collector.hpp>
#include <SBL/Models/Radius_annotator_for_particles_with_annotated_name.hpp>
#include <SBL/Models/Name_annotator_for_atoms.hpp>

//Particles definition: a simple atom
#include <SBL/Models/Default_annotated_atom_traits.hpp>

//Alpha-complex for particles
#include <SBL/CSB/Alpha_complex_of_molecular_model.hpp>
//Union-find engine 
#include <SBL/CADS/Union_find.hpp>

//Define a particle that is also a union-find vertex.
class Particle_traits : public SBL::Models::Default_annotated_atom_with_epick_traits
{
public:
  typedef SBL::CADS::T_Union_find_specializes<Default_annotated_atom_with_epick_traits::Particle_base> Union_find;
  typedef Union_find::Vertex                                                                 Particle_base;
};

typedef SBL::Models::T_PDB_file_loader<Particle_traits::Molecular_system>                      PDB_file_loader;
typedef SBL::Models::T_Name_annotator_for_atoms<>                                              Name_annotator;
typedef SBL::Models::T_Radius_annotator_for_particles_with_annotated_name<Particle_traits::FT> Radius_annotator;
typedef SBL::Models::T_Particle_annotator_collector<Name_annotator, Radius_annotator>          Annotations_loader;

typedef SBL::CSB::T_Alpha_complex_of_molecular_model<Particle_traits>                          Alpha_complex;
typedef Alpha_complex::Triangulation                                                           Triangulation;

int main(int argc, char *argv[]){

  //Input is a PDB file.
  if(argc < 2)
      return -1;
  
  PDB_file_loader loader;
  loader.add_input_file_name(argv[1]);
  loader.load(true, std::cout);

  //Annotates the loaded atoms.
  Annotations_loader annotator;
  std::vector<Particle_traits::Particle_base> atoms;
  for(Particle_traits::Molecular_system::Model::Atoms_iterator it = loader.get_data().get_model(loader.get_model_number()).atoms_begin(); 
      it != loader.get_data().get_model(loader.get_model_number()).atoms_end(); it++)
    {
      atoms.push_back(Particle_traits::Particle_base());
      atoms.back().build(*it);
    }
  for(unsigned i = 0; i < atoms.size(); i++)
    annotator(atoms[i]);

  //Construct the alpha-complex from the atoms in the first molecular
  //system, with an expanded radius of 1.4 A, corresponding to the
  //Solvent Accessible Surface model.
  Triangulation T;
  T.set_added_radius(loader.get_radius_of_water_probe());
  T.insert(atoms.begin(), atoms.end());
  Alpha_complex A(T);

  //Compute the number of connected components in the model
  Particle_traits::Union_find uf;
  for(Alpha_complex::Finite_vertices_iterator it = A.finite_vertices_begin(); 
      it != A.finite_vertices_end(); it++)
    uf.make_set(&*it);

  for(Alpha_complex::Finite_edges_iterator it = A.finite_edges_begin(); 
      it != A.finite_edges_end(); it++)
    if(A.classify(*it) != Alpha_complex::EXTERIOR)
      uf.union_sets(&*(*it).first->vertex((*it).second), 
		    &*(*it).first->vertex((*it).third));

  std::cout << "number of connected components: " << uf.get_number_of_independent_sets() << std::endl;

  return 0;
}

