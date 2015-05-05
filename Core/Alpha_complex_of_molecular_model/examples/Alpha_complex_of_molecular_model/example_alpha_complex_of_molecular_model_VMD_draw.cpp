#include <SBL/CSB/Alpha_complex_of_molecular_model.hpp>
#include <SBL/Models/Atom_with_flat_info_and_annotations_traits.hpp>
#include <SBL/Models/PDB_file_loader.hpp>
#include <iostream>

#include <SBL/IO/Alpha_complex_of_molecular_model_molecular_draw.hpp>
#include <SBL/IO/VMD_drawer.hpp>

typedef SBL::Models::T_Atom_with_flat_info_and_annotations_traits<>        Particle_traits;
typedef SBL::Models::T_PDB_file_loader<Particle_traits::Molecular_system>  Molecular_geometry_loader;
typedef Particle_traits::Annotator_default                                 Particle_annotator;
typedef SBL::CSB::T_Alpha_complex_of_molecular_model<Particle_traits>      Alpha_complex;
typedef Alpha_complex::Triangulation                                       Triangulation;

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

  //Builds the alpha-complex of the loaded atoms.
  Triangulation T(atoms.begin(), atoms.end());
  Alpha_complex A(T);

  std::ofstream out("alpha_complex_3.vmd");
  SBL::IO::VMD_drawer drawer(out);
  drawer.set_cloning(true);
  drawer.set_representation("vdw");
  drawer.set_color("blue");
  //  drawer.delete_first_representation();
  drawer << std::make_pair("Particles", std::make_pair(A.finite_vertices_begin(), A.finite_vertices_end()));
  drawer << std::make_pair("Alpha-Complex", &A);
		   
  return 0;
}

