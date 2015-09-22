//Output
#include <iostream>
#include <fstream>

//CGAL Kernels
#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Exact_spherical_kernel_3.h>

//CGAL alpha complex
#include <CGAL/Regular_triangulation_euclidean_traits_3.h>
#include <CGAL/Regular_triangulation_3.h>
#include <CGAL/Fixed_alpha_shape_vertex_base_3.h>
#include <CGAL/Fixed_alpha_shape_cell_base_3.h>
#include <CGAL/Fixed_alpha_shape_3.h>

#include <SBL/GT/Union_of_balls_boundary_3_data_structure.hpp>
#include <SBL/GT/Union_of_balls_boundary_3_builder.hpp>

#include <SBL/GT/Union_of_balls_epsilon_mesh_3.hpp>

// #include <SBL/IO/VMD_viewer.hpp>
// #include <SBL/IO/Point_3_molecular_view.hpp>

typedef CGAL::Exact_predicates_inexact_constructions_kernel                   K;

typedef CGAL::Regular_triangulation_euclidean_traits_3<K>                     Traits;
typedef CGAL::Fixed_alpha_shape_vertex_base_3<Traits>                         Vb;
typedef CGAL::Fixed_alpha_shape_cell_base_3<Traits>                           Cb;
typedef CGAL::Triangulation_data_structure_3<Vb, Cb>                          Tds;
typedef CGAL::Regular_triangulation_3<Traits, Tds>                            Rt;
typedef CGAL::Fixed_alpha_shape_3<Rt>                                         Alpha_complex;

typedef SBL::GT::T_Union_of_balls_boundary_3_data_structure<Alpha_complex>    Boundary;
typedef SBL::GT::T_Union_of_balls_boundary_3_builder<Boundary>                Boundary_builder;

typedef SBL::GT::T_Union_of_balls_epsilon_mesh_3<Boundary>                    Mesher;

typedef K::Point_3                                                            Point_3;
typedef K::Sphere_3                                                           Sphere_3;
typedef std::vector<Sphere_3>                                                 Sphere_vector;

int main(int argc, char *argv[])
{
  if(argc < 2) return -1;

  std::ifstream in(argv[1]);
  if(!in.is_open()) return -1;

  Sphere_vector spheres;
  while(!in.eof())
    {
      double x, y, z, r;
      in >> x >> y >> z >> r;
      if(in.eof())
	continue;
      spheres.push_back(Sphere_3(Point_3(x, y, z), r*r));
    }
  in.close();

  double epsilon = 0.1;
  if(argc > 2)
    epsilon = atof(argv[2]);

  Boundary boundary(spheres.begin(), spheres.end());
  Boundary_builder boundary_builder;
  boundary_builder(boundary);

  Mesher mesher;
  std::vector<Point_3> points;
  mesher(boundary, epsilon, std::back_inserter(points));


  // std::ofstream out("sampling.vmd");
  // SBL::IO::VMD_viewer viewer(out);
  // viewer.set_vertex_radius(epsilon/2);
  // viewer << std::make_pair("Sampling", std::make_pair(points.begin(), points.end()));
  // out.close();
  

  return 0;
 
}
