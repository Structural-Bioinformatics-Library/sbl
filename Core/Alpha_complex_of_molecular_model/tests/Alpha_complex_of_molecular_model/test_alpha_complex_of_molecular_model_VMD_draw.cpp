#include <iostream>

//Load a PDB file
#include <SBL/Models/PDB_file_loader.hpp>
//Particles definition: a simple atom
#include <SBL/Models/Default_atom_traits.hpp>
//Alpha-complex for particles
#include <SBL/CSB/Alpha_complex_of_molecular_model.hpp>
//VMD draw
#include <SBL/IO/Alpha_complex_of_molecular_model_VMD_draw.hpp>
#include <SBL/IO/VMD_drawer.hpp>

typedef SBL::Models::T_PDB_file_loader<SBL::Models::Default_atom_with_epick_traits::Molecular_system> PDB_file_loader;
typedef SBL::CSB::T_Alpha_complex_of_molecular_model
<SBL::Models::Default_atom_with_epick_traits, 
 CGAL::Alpha_shape_vertex_base_3, CGAL::Alpha_shape_cell_base_3, CGAL::Alpha_shape_3>                 Alpha_complex;
typedef Alpha_complex::Triangulation                                                                  Triangulation;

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

  std::ofstream out("alpha_complex_3.vmd");
  SBL::IO::VMD_drawer drawer(out);
  drawer.set_cloning(true);
  drawer.set_default_representation("vdw");
  drawer.set_default_color("blue");
  drawer.delete_first_representation();
  drawer << std::make_pair("Particles", std::make_pair(A.finite_vertices_begin(), A.finite_vertices_end()));
		   
  return 0;
}

