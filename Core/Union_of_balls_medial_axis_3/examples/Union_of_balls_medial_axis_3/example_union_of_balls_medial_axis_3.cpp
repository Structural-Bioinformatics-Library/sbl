//Output
#include <iostream>
#include <fstream>

//CGAL Kernels
#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Exact_predicates_exact_constructions_kernel_with_sqrt.h>
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Exact_spherical_kernel_3.h>

//CGAL alpha complex
#include <CGAL/Regular_triangulation_euclidean_traits_3.h>
#include <CGAL/Regular_triangulation_3.h>
#include <CGAL/Fixed_alpha_shape_vertex_base_3.h>
#include <CGAL/Fixed_alpha_shape_cell_base_3.h>
#include <CGAL/Fixed_alpha_shape_3.h>

#include "ABS-core/GT/Union_of_balls_boundary_3_data_structure.hpp"
#include "ABS-core/GT/Union_of_balls_boundary_3_builder.hpp"

#include <CGAL/CORE_Expr.h>
#include "ABS-core/GT/Union_of_balls_medial_axis_3_data_structure.hpp"
#include "ABS-core/GT/Union_of_balls_medial_axis_3_builder.hpp"

using namespace GT;

//3 possibilities for kernels

//-- inexact alpha-complex, exact spherical: epick / epeck
typedef CGAL::Exact_predicates_inexact_constructions_kernel   Epick;
typedef CGAL::Exact_predicates_exact_constructions_kernel_with_sqrt   Epeckws;
typedef Epick                                                 K;
//typedef Epeckws                                               K;


typedef CGAL::Regular_triangulation_euclidean_traits_3<K>   Traits;
typedef CGAL::Fixed_alpha_shape_vertex_base_3<Traits>       Vb;
typedef CGAL::Fixed_alpha_shape_cell_base_3<Traits>         Cb;
typedef CGAL::Triangulation_data_structure_3<Vb, Cb>        Tds;
typedef CGAL::Regular_triangulation_3<Traits, Tds>          Rt;
typedef CGAL::Fixed_alpha_shape_3<Rt>                       Alpha_complex;

typedef T_Union_of_balls_boundary_3_data_structure
<Alpha_complex>                                             Boundary;
typedef T_Union_of_balls_boundary_3_builder<Boundary, Epeckws::FT>       Boundary_builder;

//FOR EXACT COMPUTATION OF DELAUNAY
typedef T_Union_of_balls_medial_axis_3_data_structure<Alpha_complex, Epeckws::FT > Medial_axis;
typedef CGAL::Algebraic_kernel_for_spheres_2_3<Epeckws::FT> AK;
typedef CGAL::Spherical_kernel_3<Epeckws, AK> Spherical_kernel_3;

//FOR INTERVAL COMPUTATION OF DELAUNAY
// typedef T_Union_of_balls_medial_axis_3_data_structure<Alpha_complex, 
// 						      Epick::FT> Medial_axis;
// typedef CGAL::Algebraic_kernel_for_spheres_2_3<CGAL::Interval_nt<false> > AK;
// typedef CGAL::Spherical_kernel_3<CGAL::Simple_cartesian<CGAL::Interval_nt<false> >, AK> Spherical_kernel_3;

typedef T_Union_of_balls_medial_axis_3_builder<Medial_axis> Medial_axis_builder;

typedef K::Point_3                                          Point_3;
typedef K::Sphere_3                                         Sphere_3;
typedef std::vector<Sphere_3>                               Sphere_vector;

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
      spheres.push_back(Sphere_3(Point_3(x, y, z), (r)*(r)));
    }
  in.close();

  Boundary boundary(spheres.begin(), spheres.end());
  Boundary_builder b_builder;
  b_builder(boundary);
  
  Medial_axis medial_axis(boundary, Spherical_kernel_3());
  std::cout << "number of boundary points: " << medial_axis.get_Delaunay_triangulation().number_of_vertices() << std::endl;
  std::cout << "number of Delaunay cells: " << medial_axis.get_Delaunay_triangulation().number_of_cells();
  Medial_axis_builder ma_builder;
  ma_builder(medial_axis);
  std::cout << "number of medial axis vertices: " << medial_axis.size_of_vertices() << std::endl;
  return 0;
}
