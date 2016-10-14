#include <SBL/CSB/Alpha_complex_of_molecular_model.hpp>
#include <SBL/GT/Union_of_balls_boundary_3_data_structure.hpp>
#include <SBL/GT/Union_of_balls_boundary_3_builder.hpp>
#include <SBL/Models/Atom_with_flat_info_and_annotations_traits.hpp>
#include <SBL/Models/PDB_file_loader.hpp>
#include <iostream>

//Module
#include <SBL/Modules/Union_of_balls_mesh_3_module.hpp>

//Traits class defining the particle types
typedef SBL::Models::T_Atom_with_flat_info_and_annotations_traits<>                       Particle_traits;
typedef Particle_traits::Annotator_default                                                Particle_annotator;
typedef SBL::Models::T_PDB_file_loader<Particle_traits::Molecular_system>                 Molecular_geometry_loader;
  typedef SBL::CSB::T_Alpha_complex_of_molecular_model<Particle_traits>                   Alpha_complex;

//Module Traits
class Module_traits
{
public:

  typedef SBL::GT::T_Union_of_balls_boundary_3_data_structure<Alpha_complex>              Union_of_balls_boundary_3;
};

typedef SBL::GT::T_Union_of_balls_boundary_3_builder<Module_traits::Union_of_balls_boundary_3>       Boundary_builder;

typedef SBL::Modules::T_Union_of_balls_mesh_3_module<Module_traits> Mesh_module;

int main(int argc, char *argv[]){
  if(argc < 2)
      return -1;

  std::string viewer_name = "none";
  if(argc >= 3)
    viewer_name = argv[2];
  
  //Loads a PDB file.
  Molecular_geometry_loader loader;
  loader.add_input_file_name(argv[1]);
  loader.load(true, std::cout);

  //Annotates the loaded atoms (default radii + 1.4 A from SAS model).
  Particle_annotator annotator;
  annotator.load(true, std::cout);
  std::vector<Particle_traits::Particle_type> atoms(loader.get_geometric_model().atoms_begin(),
						    loader.get_geometric_model().atoms_end());
  for(unsigned i = 0; i < atoms.size(); i++)
    annotator(atoms[i]);

  //Builds the alpha-complex of the loaded atoms.
  Alpha_complex::Triangulation T(atoms.begin(), atoms.end());
  Alpha_complex A(T);

  Module_traits::Union_of_balls_boundary_3 boundary(A);
  Boundary_builder boundary_builder;
  boundary_builder(boundary);

  Mesh_module::set_sampling_viewer(viewer_name);
  Mesh_module::set_epsilon(1);
  Mesh_module mesh_module;
  mesh_module.get_boundary() = &boundary;
  mesh_module.run(true, std::cout);
  mesh_module.statistics(std::cout);
  mesh_module.report("example_union_of_balls_mesh_3_module");

  return 0;
}


