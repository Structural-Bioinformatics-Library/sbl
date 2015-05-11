#include <SBL/CSB/Alpha_complex_of_molecular_model.hpp>
#include <SBL/GT/Union_of_balls_boundary_3_data_structure.hpp>
#include <SBL/Models/Atom_with_flat_info_and_annotations_traits.hpp>
#include <SBL/Models/PDB_file_loader.hpp>
#include <iostream>

//Module
#include <SBL/Modules/Union_of_balls_boundary_3_module.hpp>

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
typedef SBL::Modules::T_Union_of_balls_boundary_3_module<Module_traits>                   Boundary_module;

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
  Alpha_complex::Triangulation T(atoms.begin(), atoms.end());
  Alpha_complex A(T);

  Boundary_module boundary_module;
  boundary_module.get_alpha_complex() = &A;
  boundary_module.run(true, std::cout);
  boundary_module.statistics(std::cout);

  return 0;
}


