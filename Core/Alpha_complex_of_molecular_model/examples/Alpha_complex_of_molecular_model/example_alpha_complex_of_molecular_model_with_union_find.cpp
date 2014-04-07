#include <iostream>

//The particle is the default atom of ESBTL. The coordinates of the
//atom are represented using double, as defined in the EPICK kernel of
//CGAL.
#include "ABS-models/Default_atom_traits.hpp"

//Instantiation of the alpha-complex for that type of particle. Note
//that we need to instantiate the functor for constructing the
//alpha-complex.
#include "ABS-core/CSB/Alpha_complex_of_molecular_model_with_union_find.hpp"

typedef CSB::T_Alpha_complex_of_molecular_model_with_union_find
<Default_atom_with_epick_traits>                                    Alpha_complex;
typedef Alpha_complex::
Triangulation_of_molecular_model                                    Triangulation;
typedef Alpha_complex::Union_find_for_particles                     Union_find_for_particles;
typedef Alpha_complex::Union_find_for_contacts_order_4              Union_find_for_contacts_order_4;

//Representation of a molecular system in ESBTL
typedef Default_atom_with_epick_traits::Molecular_system            Molecular_system;

//Serialization of vertices of the alpha-complex
#include <boost/archive/xml_oarchive.hpp>
#include "ABS-core/GT/IO/Regular_triangulation_3_serialization_output_traits.hpp"
typedef GT::T_Regular_triangulation_3_serialization_output_traits<Alpha_complex> Serialization_traits;
typedef Serialization_traits::Vertex_with_base_serialization_output Particle_serializer;

int main(int argc, char *argv[]){

  //Input is a PDB file.
  if(argc < 2)
      return -1;
  
  //Instantiation of the parser of PDB file. Here, two molecular
  //systems will be constructed: the first one will contains all the
  //atoms of the molecule, the second one all the hetero-atoms (e.g.
  //the water molecules).
  ESBTL::PDB_line_selector                         sel;
  std::vector<Molecular_system>                    systems;
  ESBTL::All_atom_system_builder<Molecular_system> builder(systems,sel.max_nb_systems());
  ESBTL::read_a_pdb_file(argv[1], sel, builder, 
			 ESBTL::Accept_all_occupancy_policy< ESBTL::PDB::Line_format<> >()); 

  //Construct the alpha-complex from the atoms in the first molecular
  //system, with an expanded radius of 1.4 A, corresponding to the
  //Solvent Accessible Surface model.
  
  Triangulation T(systems[0].get_model(1).atoms_begin(), 
		  systems[0].get_model(1).atoms_end(), 1.4);
  Alpha_complex A(T);

  //Compute the number of connected components in the model
  Union_find_for_particles uf;
  for(Alpha_complex::Finite_vertices_iterator it = A.finite_vertices_begin(); 
      it != A.finite_vertices_end(); it++)
    uf.make_set(&*it);

  for(Alpha_complex::Finite_edges_iterator it = A.finite_edges_begin(); 
      it != A.finite_edges_end(); it++)
    if(A.classify(*it) != Alpha_complex::EXTERIOR)
      uf.union_sets(&*(*it).first->vertex((*it).second), 
		    &*(*it).first->vertex((*it).third));

  std::cout << "number of connected components: " << uf.get_number_of_independent_sets() << std::endl;

  Union_find_for_contacts_order_4 uf4;
  for(Alpha_complex::All_cells_iterator it = A.cells_begin(); it != A.cells_end(); it++)
    if(A.classify(it) == Alpha_complex::EXTERIOR)
      uf4.make_set(&*it);

  for(Alpha_complex::All_facets_iterator it = A.facets_begin(); it != A.facets_end(); it++)
    if(A.classify(*it) == Alpha_complex::EXTERIOR)
      uf4.union_sets(&*(*it).first, &*(*it).first->neighbor((*it).second));

  std::cout << "number of cavities: " 
	    << uf4.get_number_of_independent_sets() - 1 << std::endl;


  return 0;
}

