#include <SBL/IO/Weighted_point_serialize.hpp>
#include <SBL/CSB/Alpha_complex_of_molecular_model.hpp>
#include <SBL/IO/Alpha_complex_of_molecular_model_molecular_view.hpp>
#include <SBL/GT/Union_of_balls_boundary_3_data_structure.hpp>
#include <SBL/Models/Geometric_particle_traits.hpp>
#include <SBL/Models/Spheres_3_file_loader.hpp>
#include <iostream>

//Module
#include <SBL/Modules/Union_of_balls_surface_volume_3_module.hpp>

//Traits class defining the particle types     
typedef SBL::Models::T_Geometric_particle_traits<>                             Particle_traits;
typedef Particle_traits::Geometric_kernel                                      K;
//xfc typedef SBL::Models::T_Spheres_3_file_loader <CGAL::Weighted_point<K::Point_3, K::FT>,  K::Point_3>                         Molecular_geometry_loader;
typedef SBL::Models::T_Spheres_3_file_loader <CGAL::Weighted_point_3<K>,  K::Point_3>                         Molecular_geometry_loader;

//Module Traits
class Module_traits
{
public:
  typedef SBL::CSB::T_Alpha_complex_of_molecular_model<Particle_traits>        Alpha_complex;
};
typedef SBL::Modules::T_Union_of_balls_surface_volume_3_module<Module_traits>  Surface_volume_module;

int main(int argc, char *argv[]){
  if(argc < 2)
      return -1;
  
  //Loads a file listing 3D spheres.
  Molecular_geometry_loader loader;
  loader.add_input_file_name(argv[1]);
  loader.load(true, std::cout);

  //Builds the alpha-complex of the loaded atoms.
  Module_traits::Alpha_complex::Triangulation T(loader.get_geometric_model().begin(), loader.get_geometric_model().end());
  Module_traits::Alpha_complex A(T);

  Surface_volume_module surface_volume_module;
  surface_volume_module.get_alpha_complex() = &A;
  surface_volume_module.run(true, std::cout);
  surface_volume_module.statistics(std::cout);

  return 0;
}
