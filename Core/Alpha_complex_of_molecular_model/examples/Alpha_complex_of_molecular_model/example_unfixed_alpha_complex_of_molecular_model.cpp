#include <SBL/CSB/Alpha_complex_of_molecular_model.hpp>
#include <SBL/Models/Atom_with_flat_info_and_annotations_traits.hpp>
#include <SBL/Models/PDB_file_loader.hpp>
#include <iostream>

typedef SBL::Models::T_Atom_with_flat_info_and_annotations_traits<>                    Particle_traits;
typedef SBL::Models::T_PDB_file_loader<Particle_traits::Molecular_system>              Molecular_geometry_loader;
typedef Particle_traits::Annotator_default                                             Particle_annotator;
typedef SBL::CSB::T_Alpha_complex_of_molecular_model<Particle_traits, 
						     CGAL::Alpha_shape_vertex_base_3, 
						     CGAL::Alpha_shape_cell_base_3,
						     CGAL::Alpha_shape_3>              Alpha_complex;
typedef Alpha_complex::Triangulation                                                   Triangulation;

int main(int argc, char *argv[]){

  if(argc < 2)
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
  for(unsigned i = 0; i < atoms.size(); i++)
    annotator(atoms[i]);

  //Builds the alpha-complex of the loaded atoms (GENERAL mode is set
  //to include all simplices, as opposed to the default REGULARIZED
  //mode)
  Triangulation T(atoms.begin(), atoms.end());
  Alpha_complex A(T);
  A.set_mode(Alpha_complex::GENERAL);

  //Number of simplices in the alpha-complex
  unsigned nb_v = 0, nb_e = 0, nb_f = 0, nb_c = 0;
  for(Alpha_complex::Finite_vertices_iterator it = A.finite_vertices_begin(); it != A.finite_vertices_end(); it++)
    if(A.classify(it)  != Alpha_complex::EXTERIOR) nb_v++;
  for(Alpha_complex::Finite_edges_iterator    it = A.finite_edges_begin()   ; it != A.finite_edges_end()   ; it++)
    if(A.classify(*it) != Alpha_complex::EXTERIOR) nb_e++;
  for(Alpha_complex::Finite_facets_iterator   it = A.finite_facets_begin()  ; it != A.finite_facets_end()  ; it++)
    if(A.classify(*it) != Alpha_complex::EXTERIOR) nb_f++;
  for(Alpha_complex::Finite_cells_iterator    it = A.finite_cells_begin()   ; it != A.finite_cells_end()   ; it++)
    if(A.classify(it)  != Alpha_complex::EXTERIOR) nb_c++;

  std::cout << "(alpha = 0) #v, #e, #f, #c: " << nb_v << " " << nb_e << " " << nb_f << " " << nb_c << std::endl;

  if(argc < 3)
      return 0;

  //If an alpha value was given, change the alpha value of the
  //alpha-complex and recompute the number of simplices in the
  //alpha-complex.
  double alpha = atof(argv[2]);
  A.set_alpha(alpha);
  nb_v = 0, nb_e = 0, nb_f = 0, nb_c = 0;

  for(Alpha_complex::Finite_vertices_iterator it = A.finite_vertices_begin(); it != A.finite_vertices_end(); it++)
    if(A.classify(it)  != Alpha_complex::EXTERIOR) nb_v++;
  for(Alpha_complex::Finite_edges_iterator    it = A.finite_edges_begin()   ; it != A.finite_edges_end()   ; it++)
    if(A.classify(*it) != Alpha_complex::EXTERIOR) nb_e++;
  for(Alpha_complex::Finite_facets_iterator   it = A.finite_facets_begin()  ; it != A.finite_facets_end()  ; it++)
    if(A.classify(*it) != Alpha_complex::EXTERIOR) nb_f++;
  for(Alpha_complex::Finite_cells_iterator    it = A.finite_cells_begin()   ; it != A.finite_cells_end()   ; it++)
    if(A.classify(it)  != Alpha_complex::EXTERIOR) nb_c++;

  std::cout << "(alpha = " << alpha << ") #v, #e, #f, #c: " << nb_v << " " << nb_e << " " << nb_f << " " << nb_c << std::endl;

  return 0;
}

