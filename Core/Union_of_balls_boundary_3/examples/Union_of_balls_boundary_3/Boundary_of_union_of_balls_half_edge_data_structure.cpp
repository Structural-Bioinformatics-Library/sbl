//Output
#include <iostream>
#include <fstream>

//CGAL alpha complex
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Regular_triangulation_euclidean_traits_3.h>
#include <CGAL/Regular_triangulation_3.h>
#include <CGAL/Fixed_alpha_shape_vertex_base_3.h>
#include <CGAL/Fixed_alpha_shape_cell_base_3.h>
#include <CGAL/Fixed_alpha_shape_3.h>

#include "GT/Union_of_balls_boundary_data_structure.hpp>

using namespace GT;

typedef CGAL::Exact_predicates_inexact_constructions_kernel K;
typedef CGAL::Regular_triangulation_euclidean_traits_3<K>   Traits;
typedef CGAL::Fixed_alpha_shape_vertex_base_3<Traits>       Vb;
typedef CGAL::Fixed_alpha_shape_cell_base_3<Traits>         Cb;
typedef CGAL::Triangulation_data_structure_3<Vb, Cb>        Tds;
typedef CGAL::Regular_triangulation_3<Traits, Tds>          Rt;
typedef CGAL::Fixed_alpha_shape_3<Rt>                       Alpha_complex;

typedef T_Union_of_balls_boundary_data_structure
<Alpha_complex>                                             UBB_DS;

typedef Traits::Weighted_point                              Weighted_point;
typedef K::Point_3                                          Point_3;
typedef std::vector<Weighted_point>                         Weighted_point_vector;

int main(int argc, char *argv[])
{
  std::ifstream in("test.txt");
  unsigned n;
  in >> n;
  std::vector<Weighted_point> spheres;
  for(unsigned i = 0; i < n; i++)
    {
      K::FT x, y, z, r;
      in >> x >> y >> z >> r;
      spheres.push_back(Weighted_point(Point_3(x, y, z), (r+1.4)*(r+1.4)));
    }
  in.close();

  Alpha_complex A(spheres.begin(), spheres.end());
  UBB_DS HDS;
  std::cout << "number of vertices: " << HDS.size_of_vertices() << std::endl;
  std::cout << "number of halfedges: " << HDS.size_of_halfedges() << std::endl;
  std::cout << "number of faces: " << HDS.size_of_faces() << std::endl;
  std::cout << "number of c.c. of faces: " 
	    << HDS.get_number_of_connected_components_of_faces() << std::endl;
  std::cout << "number of exterior c.c.s of faces: " 
	    << HDS.get_number_of_exterior_connected_components_of_faces() << std::endl;
  std::cout << "size of first exterior c.c. of faces: " 
	    << HDS.get_exterior_connected_component_of_faces(0).size() << std::endl;
  unsigned nb_holes = 0;
  for(UBB_DS::Face_iterator it = HDS.faces_begin(); it != HDS.faces_end(); it++)
    nb_holes += HDS.get_number_of_holes(it);
  std::cout << "total number of holes: " << nb_holes << std::endl;

  return 0;
}
