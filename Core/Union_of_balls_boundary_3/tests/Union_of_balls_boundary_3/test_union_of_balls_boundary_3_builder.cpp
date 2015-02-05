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

  std::cout << "number of vertices: " << boundary.size_of_vertices() << std::endl;
  std::cout << "number of halfedges: " << boundary.size_of_halfedges() << std::endl;
  std::cout << "number of faces: " << boundary.size_of_faces() << std::endl;
  std::cout << "number of c.c. of faces: " 
	    << boundary.get_number_of_connected_components_of_faces() << std::endl;
  std::cout << "number of exterior c.c.s of faces: " 
	    << boundary.get_number_of_exterior_connected_components_of_faces() << std::endl;
  std::cout << "size of first exterior c.c. of faces: " 
	    << boundary.get_exterior_connected_component_of_faces(0).size() << std::endl;
  unsigned nb_holes = 0;
  for(Boundary::Face_iterator it = boundary.faces_begin(); it != boundary.faces_end(); it++)
    nb_holes += boundary.get_number_of_holes(it);
  std::cout << "total number of holes: " << nb_holes << std::endl;

  return 0;
}
