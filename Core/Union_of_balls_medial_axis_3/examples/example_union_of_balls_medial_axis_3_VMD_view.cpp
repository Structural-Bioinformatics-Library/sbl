#include <iostream>
#include <fstream>

#include <SBL/Models/Geometric_particle_traits.hpp>

#include <SBL/CSB/Alpha_complex_of_molecular_model.hpp>
#include <SBL/GT/Union_of_balls_boundary_3_data_structure.hpp>
#include <SBL/GT/Union_of_balls_boundary_3_builder.hpp>

#include <SBL/GT/Union_of_balls_medial_axis_3_data_structure.hpp>
#include <SBL/GT/Union_of_balls_medial_axis_3_builder.hpp>

#include <SBL/IO/VMD_viewer.hpp>
#include <SBL/IO/Union_of_balls_medial_axis_3_molecular_view.hpp>

typedef SBL::Models::T_Geometric_particle_traits<>                            Particle_traits;
typedef Particle_traits::Geometric_kernel                                     K;

typedef SBL::CSB::T_Alpha_complex_of_molecular_model<Particle_traits>         Alpha_complex;
typedef SBL::GT::T_Union_of_balls_boundary_3_data_structure<Alpha_complex>    Boundary;
typedef SBL::GT::T_Union_of_balls_boundary_3_builder<Boundary>                Boundary_builder;

typedef SBL::GT::T_Union_of_balls_medial_axis_3_data_structure<Alpha_complex> Medial_axis;
typedef SBL::GT::T_Union_of_balls_medial_axis_3_builder<Medial_axis>          Medial_axis_builder;

int main(int argc, char *argv[]){

  if(argc < 2) return -1;

  std::ifstream in(argv[1]);
  std::vector<K::Sphere_3> spheres;
  while(!in.eof())
    {
      K::Point_3 p;
      K::FT r;
      in >> p >> r;
      if(!in.eof())
	spheres.push_back(K::Sphere_3(p, r*r));
    }
  in.close();

  Boundary boundary(spheres.begin(), spheres.end());
  Boundary_builder boundary_builder;
  boundary_builder(boundary);

  Medial_axis medial_axis(boundary);
  Medial_axis_builder medial_axis_builder;
  medial_axis_builder(medial_axis);

  std::ofstream out("medial_axis.vmd");
  {
    SBL::IO::VMD_viewer viewer(out);
    std::vector<Medial_axis::Sphere_3> maximal_spheres;
    for(Medial_axis::Vertex_iterator it = medial_axis.vertices_begin(); it != medial_axis.vertices_end(); it++)
      maximal_spheres.push_back(it->get_maximal_sphere());
    viewer << std::make_pair("Maximal Spheres", std::make_pair(maximal_spheres.begin(), maximal_spheres.end()));
    viewer << std::make_pair("Medial Axis", &medial_axis);
  }
  out.close();

  return 0;
 
}
