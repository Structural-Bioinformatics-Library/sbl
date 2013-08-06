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
#include <CGAL/Timer.h> 

#include "GT/Union_of_balls_boundary_ds.hpp"
#include "GT/Union_of_balls_boundary_builder.hpp"

#include <CGAL/Implicit_surface_3.h>
#include "GT/Epsilon_Hausdorff_squared_distance_of_implicit_surfaces.hpp"

using namespace GT;

typedef CGAL::Exact_predicates_inexact_constructions_kernel K;
typedef CGAL::Regular_triangulation_euclidean_traits_3<K>   Traits;
typedef CGAL::Fixed_alpha_shape_vertex_base_3<Traits>       Vb;
typedef CGAL::Fixed_alpha_shape_cell_base_3<Traits>         Cb;
typedef CGAL::Triangulation_data_structure_3<Vb, Cb>        Tds;
typedef CGAL::Regular_triangulation_3<Traits, Tds>          Rt;
typedef CGAL::Fixed_alpha_shape_3<Rt>                       Alpha_complex;

typedef T_Union_of_balls_boundary_ds<Alpha_complex>         UBB_DS;
typedef T_Union_of_balls_boundary_builder<UBB_DS>           Builder;

typedef Traits::Weighted_point                              Weighted_point;
typedef K::Point_3                                          Point_3;
typedef std::vector<Weighted_point>                         Weighted_point_vector;

struct Ubb_function
{
  const UBB_DS* m_ubb;
  Ubb_function(const UBB_DS& ubb):m_ubb(&ubb){}
  K::FT operator()(const K::Point_3& p)const
  {
    if(this->m_ubb->is_exterior(p))
      return 1;
    else 
      return -1;   
  }
};

typedef  CGAL::Implicit_surface_3<K, Ubb_function>   Implicit_ubb_face;
typedef std::vector<Implicit_ubb_face>               Implicit_ubb_face_vector;

typedef T_Epsilon_Hausdorff_squared_distance_of_implicit_surfaces<K> Hausdorff;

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

  // spheres.push_back(Weighted_point(Point_3(0, 0, 0), 0.6));
  // spheres.push_back(Weighted_point(Point_3(1, 0, 0), 0.6));
  // spheres.push_back(Weighted_point(Point_3(0, 1, 0), 0.6));
  // spheres.push_back(Weighted_point(Point_3(1, 1, 0), 0.6));
  // spheres.push_back(Weighted_point(Point_3(0, 0, 1), 0.6));
  // spheres.push_back(Weighted_point(Point_3(1, 0, 1), 0.6));
  // spheres.push_back(Weighted_point(Point_3(0, 1, 1), 0.6));
  // spheres.push_back(Weighted_point(Point_3(1, 1, 1), 0.6));

  CGAL::Timer  timer;
  timer.reset();
  timer.start();
  Alpha_complex A(spheres.begin(), spheres.end());
  timer.stop();
  std::cout << "time: " << timer.time() << " seconds" << std::endl;
  std::cout << "number of AC vertices: " << A.number_of_vertices() << std::endl;
  std::cout << "number of AC edges: " << A.number_of_finite_edges() << std::endl;
  std::cout << "number of AC facets: " << A.number_of_finite_facets() << std::endl;
  UBB_DS HDS;
  Builder builder;
  timer.reset();
  timer.start();
  builder(HDS, A, 2);
  timer.stop();
  std::cout << "time: " << timer.time() << " seconds" << std::endl;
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

  Implicit_ubb_face surface_1(Ubb_function(HDS),
			      K::Sphere_3(K::Point_3(0, 0, 0), 10));
  Implicit_ubb_face surface_2(Ubb_function(HDS),
			      K::Sphere_3(K::Point_3(0, 0, 0), 10));
  Hausdorff::result_type res = Hausdorff()(0.1, surface_1, surface_2);
  
  std::cout << -CGAL::sqrt(res.first.first) << " "
	    << CGAL::sqrt(res.first.second) << " " 
	    << -CGAL::sqrt(res.second.first) << " "
	    << CGAL::sqrt(res.second.second) << std::endl;

  return 0;
}
