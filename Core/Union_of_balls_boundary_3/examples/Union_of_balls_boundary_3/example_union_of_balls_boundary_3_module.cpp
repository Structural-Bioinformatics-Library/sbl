#include <iostream>

#include <SBL/CSB/Alpha_complex_of_molecular_model.hpp>

#include <SBL/GT/Union_of_balls_boundary_3_data_structure.hpp>

#include <SBL/Models/Atom_with_flat_info_and_annotations_traits.hpp>

#include <SBL/IO/Molecular_system_loader.hpp>

//Module
#include <SBL/Modules/Union_of_balls_boundary_3_module.hpp>

//Traits class defining the particle types
typedef SBL::Models::T_Atom_with_flat_info_and_annotations_traits<>                       Particle_traits;
typedef Particle_traits::Annotator_default                                                Particle_annotator;
typedef SBL::IO::T_Molecular_system_loader<Particle_traits::Molecular_system>             Molecular_system_loader;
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
  Molecular_system_loader loader;
  loader.set_loaded_file_paths({argv[1]});
  bool b = loader.load(true, std::cout);

  if(!b) {return -1;}

  if(loader.get_molecular_systems().size() < 1) {return -1;}

  std::shared_ptr<Molecular_system_loader::Molecular_system> ms = loader.get_molecular_systems()[0];

  if(ms->models().size() < 1) {return -1;}

  Molecular_system_loader::Molecular_system::Model& model = (ms->models().begin())->second;

  //Annotates the loaded atoms (default radii + 1.4 A from SAS model).
  Particle_annotator annotator;
  annotator.load(true, std::cout);
  std::vector<Particle_traits::Particle_type> atoms(model.atoms_begin(),
						    model.atoms_end());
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


