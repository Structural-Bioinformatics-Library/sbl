//CGAL alpha complex
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Regular_triangulation_euclidean_traits_3.h>
#include <CGAL/Regular_triangulation_3.h>
#include <CGAL/Fixed_alpha_shape_vertex_base_3.h>
#include <CGAL/Fixed_alpha_shape_cell_base_3.h>
#include <CGAL/Fixed_alpha_shape_3.h>

#include <SBL/GT/Union_of_balls_boundary_3_data_structure.hpp>
#include <SBL/GT/Union_of_balls_boundary_3_builder.hpp>

#include <iostream>
#include <fstream>
#include <SBL/IO/VMD_drawer.hpp>
#include <SBL/IO/Union_of_balls_boundary_3_molecular_draw.hpp>

typedef CGAL::Exact_predicates_inexact_constructions_kernel      K;
typedef CGAL::Regular_triangulation_euclidean_traits_3<K>        Traits;
typedef CGAL::Fixed_alpha_shape_vertex_base_3<Traits>            Vb;
typedef CGAL::Fixed_alpha_shape_cell_base_3<Traits>              Cb;
typedef CGAL::Triangulation_data_structure_3<Vb, Cb>             Tds;
typedef CGAL::Regular_triangulation_3<Traits, Tds>               Rt;
typedef CGAL::Fixed_alpha_shape_3<Rt>                            Alpha_complex;

typedef SBL::GT::T_Union_of_balls_boundary_3_data_structure
<Alpha_complex>                                                  Boundary;

typedef SBL::GT::T_Union_of_balls_boundary_3_builder<Boundary>   Boundary_builder;
  
typedef K::Point_3                                               Point_3;
typedef K::Sphere_3                                              Sphere_3;
typedef std::vector<Sphere_3>                                    Sphere_vector;

int main(int argc, char *argv[])
{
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

  Boundary boundary(spheres.begin(), spheres.end());
  Boundary_builder builder;
  builder(boundary);

  std::ofstream out("boundary.vmd");
  SBL::IO::VMD_drawer drawer(out);
  drawer.make_new_molecule("Boundary Halfedges");
  drawer.set_graphics_color("red");
  drawer.delete_first_representation();
  drawer.add_new_representation();
  for(Boundary::Halfedge_iterator it = boundary.halfedges_begin(); it != boundary.halfedges_end(); (it++)++)
    {
      drawer << std::make_pair((const Boundary*)(&boundary), (Boundary::Halfedge_handle)it);
      out << std::endl;
    }
  
  out.close();

  return 0;
}
