#include <iostream>
#include <fstream>
#include <boost/tuple/tuple_comparison.hpp>
#include <SBL/Models/Geometric_particle_traits.hpp>

#include <SBL/CSB/Alpha_complex_of_molecular_model.hpp>
#include <SBL/GT/Union_of_balls_boundary_3_data_structure.hpp>
#include <SBL/GT/Union_of_balls_boundary_3_builder.hpp>

#include <SBL/GT/Union_of_balls_medial_axis_3_data_structure.hpp>
// #include <SBL/GT/Union_of_balls_medial_axis_3_builder.hpp>

typedef SBL::Models::T_Geometric_particle_traits<>                            Particle_traits;
typedef Particle_traits::Geometric_kernel                                     K;

typedef SBL::CSB::T_Alpha_complex_of_molecular_model<Particle_traits>         Alpha_complex;
typedef SBL::GT::T_Union_of_balls_boundary_3_data_structure<Alpha_complex>    Boundary;
typedef SBL::GT::T_Union_of_balls_boundary_3_builder<Boundary>                Boundary_builder;

typedef SBL::GT::T_Union_of_balls_medial_axis_3_data_structure<Alpha_complex> Medial_axis;
// typedef SBL::GT::T_Union_of_balls_medial_axis_3_builder<Medial_axis>          Medial_axis_builder;

int main(int argc, char *argv[]){

  if(argc < 2) return -1;
  boost::tuple<Medial_axis::Vertex_handle, Medial_axis::Vertex_handle> v1;
  boost::tuple<Medial_axis::Vertex_handle, Medial_axis::Vertex_handle> v2;
  if(v1 < v2)
    return 0;
  // std::ifstream in(argv[1]);
  // std::vector<K::Sphere_3> spheres;
  // while(!in.eof())
  //   {
  //     K::Point_3 p;
  //     K::FT r;
  //     in >> p >> r;
  //     if(!in.eof())
  // 	spheres.push_back(K::Sphere_3(p, r*r));
  //   }
  // in.close();

  // Boundary boundary(spheres.begin(), spheres.end());
  // Boundary_builder boundary_builder;
  // boundary_builder(boundary);

  // Medial_axis medial_axis(boundary);
  // Medial_axis_builder medial_axis_builder;
  // medial_axis_builder(medial_axis);

  // std::cout << "number of vertices in medial axis: " << medial_axis.size_of_vertices() << std::endl;
  // std::cout << "number of edges in medial axis: " << medial_axis.size_of_halfedges()/2 << std::endl;
  // std::cout << "number of faces in medial axis: " << medial_axis.size_of_faces() << std::endl;

  return 0; 
}
