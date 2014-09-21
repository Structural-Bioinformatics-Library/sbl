#include <iostream>

//Load a PDB file
#include <SBL/Models/PDB_file_loader.hpp>
//Particles definition: a simple atom
#include <SBL/Models/Default_atom_traits.hpp>
//Alpha-complex for particles
#include <SBL/CSB/Alpha_complex_of_molecular_model.hpp>
//Union-find engine 
#include <SBL/CADS/Union_find.hpp>

typedef SBL::Models::T_PDB_file_loader<SBL::Models::Default_atom_with_epick_traits::Molecular_system> PDB_file_loader;

//Define a particle that is also a union-find vertex.
struct Particle_traits : public SBL::Models::Default_atom_with_epick_traits
{
  typedef SBL::CADS::T_Union_find_specializes<Default_atom_with_epick_traits::Particle_base> Union_find;
  typedef Union_find::Vertex                                                                 Particle_base;
};

typedef SBL::CSB::T_Alpha_complex_of_molecular_model
<SBL::Models::Default_atom_with_epick_traits, 
 CGAL::Alpha_shape_vertex_base_3, CGAL::Alpha_shape_cell_base_3, 
 CGAL::Alpha_shape_3>                                Alpha_complex;
typedef Alpha_complex::Triangulation                 Triangulation;

int main(int argc, char *argv[]){

  //Input is a PDB file.
  if(argc < 2)
      return -1;
  
  PDB_file_loader loader;
  loader.add_input_file_name(argv[1]);
  loader.load(true, std::cout);

  //Construct the alpha-complex from the atoms in the first molecular
  //system, with an expanded radius of 1.4 A, corresponding to the
  //Solvent Accessible Surface model.
  Triangulation T;
  T.set_added_radius(loader.get_radius_of_water_probe());
  T.insert(loader.get_data().get_model(loader.get_model_number()).atoms_begin(),
	   loader.get_data().get_model(loader.get_model_number()).atoms_end());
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

