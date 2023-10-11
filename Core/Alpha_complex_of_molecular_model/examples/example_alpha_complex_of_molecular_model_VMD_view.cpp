#include <SBL/CSB/Alpha_complex_of_molecular_model.hpp>

#include <SBL/Models/Atom_with_flat_info_and_annotations_traits.hpp>

#include <SBL/IO/Molecular_system_loader.hpp>
#include <SBL/IO/Alpha_complex_of_molecular_model_molecular_view.hpp>
#include <SBL/IO/VMD_viewer.hpp>

#include <iostream>

typedef SBL::Models::T_Atom_with_flat_info_and_annotations_traits<>        Particle_traits;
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

  Molecular_system_loader::Molecular_system::Model& model = ms->get_model(1);

  //Annotates the loaded atoms (default radii + 1.4 A from SAS model).
  Particle_annotator annotator;
  annotator.load(true, std::cout);
  std::vector<Particle_traits::Particle_type> atoms(model.atoms_begin(), model.atoms_end());
  for(unsigned i = 0; i < atoms.size(); i++)
    annotator(atoms[i]);

  //Builds the alpha-complex of the loaded atoms.
  Triangulation T(atoms.begin(), atoms.end());
  Alpha_complex A(T);

  std::ofstream out("alpha_complex_3.vmd");
  SBL::IO::VMD_viewer viewer(out);
  viewer.set_cloning(true);
  viewer.set_representation("vdw");
  viewer.set_color("blue");
  //  viewer.delete_first_representation();
  viewer << std::make_pair("Particles", std::make_pair(A.finite_vertices_begin(), A.finite_vertices_end()));
  viewer << std::make_pair("Alpha-Complex", &A);
		   
  return 0;
}

