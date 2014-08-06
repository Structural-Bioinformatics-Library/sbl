//Output
#include <iostream>
#include <fstream>

//CGAL alpha complex
#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Regular_triangulation_euclidean_traits_3.h>
#include <CGAL/Regular_triangulation_3.h>
#include <CGAL/Fixed_alpha_shape_vertex_base_3.h>
#include <CGAL/Fixed_alpha_shape_cell_base_3.h>
#include <CGAL/Fixed_alpha_shape_3.h>

#include <SBL/GT/Union_of_balls_boundary_3_data_structure.hpp>
#include <SBL/GT/Union_of_balls_boundary_3_builder.hpp>

#include <CGAL/Exact_spherical_kernel_3.h>
#include <SBL/GT/Spherical_kernel_extension_3.hpp>

using namespace SBL::GT;

//3 possibilities for kernels

//-- inexact alpha-complex, exact spherical: epick / epeck
typedef CGAL::Exact_predicates_exact_constructions_kernel K;


typedef CGAL::Regular_triangulation_euclidean_traits_3<K>   Traits;
typedef CGAL::Fixed_alpha_shape_vertex_base_3<Traits>       Vb;
typedef CGAL::Fixed_alpha_shape_cell_base_3<Traits>         Cb;
typedef CGAL::Triangulation_data_structure_3<Vb, Cb>        Tds;
typedef CGAL::Regular_triangulation_3<Traits, Tds>          Rt;
typedef CGAL::Fixed_alpha_shape_3<Rt>                       Alpha_complex;

typedef T_Union_of_balls_boundary_3_data_structure
<Alpha_complex>                                             UBB_DS;

typedef T_Union_of_balls_boundary_3_builder<UBB_DS>         Builder;

typedef K::Point_3                                          Point_3;
typedef K::Sphere_3                                         Sphere_3;
typedef std::vector<Sphere_3>                               Sphere_vector;

typedef SBL::GT::T_Spherical_kernel_extension_3<CGAL::Exact_spherical_kernel_3> Spherical_kernel_extension_3;
typedef Spherical_kernel_extension_3::T_Construct_circular_arc_oriented_angle_3<CGAL::Interval_nt<> >   Construct_circular_arc_oriented_angle_3;

int main(int argc, char *argv[])
{
  std::ifstream in(argv[1]);
  if(!in.is_open())
    return -1;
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

  UBB_DS HDS(spheres.begin(), spheres.end());
  Builder builder;
  builder(HDS);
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
   {
    std::cout << "number of holes for face of " << it->get_dual_simplex()->point() << ": " << HDS.get_number_of_holes(it) << std::endl;
    nb_holes += HDS.get_number_of_holes(it);
   }
  std::cout << "total number of holes: " << nb_holes << std::endl;
  for(UBB_DS::Halfedge_iterator it = HDS.halfedges_begin(); it != HDS.halfedges_end(); it++)
   {
     CGAL::Exact_spherical_kernel_3::Circular_arc_3 C1 = HDS.get_circular_arc<CGAL::Exact_spherical_kernel_3>(it);
     CGAL::Exact_spherical_kernel_3::Circular_arc_3 C2 = HDS.get_circular_arc<CGAL::Exact_spherical_kernel_3>(it->opposite());
     std::cout << it->face()->get_dual_simplex()->point() << std::endl;
     std::cout << it->opposite()->face()->get_dual_simplex()->point() << std::endl;
     std::cout << Construct_circular_arc_oriented_angle_3()(C1) << " " << Construct_circular_arc_oriented_angle_3()(C2) << std::endl;
   }

  return 0;
}
