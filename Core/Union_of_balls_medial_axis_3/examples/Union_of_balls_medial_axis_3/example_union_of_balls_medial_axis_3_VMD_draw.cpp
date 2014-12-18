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

#include <SBL/GT/Union_of_balls_medial_axis_3_data_structure.hpp>
#include <SBL/GT/Union_of_balls_medial_axis_3_builder.hpp>

#include <SBL/IO/VMD_drawer.hpp>
#include <SBL/IO/Union_of_balls_medial_axis_3_molecular_draw.hpp>


//3 kernels: one for the input alpha-complex, one for the
//representation of boundary points, and one for the Delaunay
//computation.

// //-- inexact alpha-complex, exact spherical: epick / epeck
// typedef CGAL::Exact_predicates_exact_constructions_kernel_with_sqrt           EK;
// typedef CGAL::Exact_predicates_exact_constructions_kernel_with_sqrt           MAK;
// typedef CGAL::Exact_predicates_inexact_constructions_kernel                   K;

typedef CGAL::Simple_cartesian<CGAL::Interval_nt<false> >                     EK;
typedef CGAL::Exact_predicates_inexact_constructions_kernel                   MAK;
typedef CGAL::Exact_predicates_inexact_constructions_kernel                   K;

typedef CGAL::Regular_triangulation_euclidean_traits_3<K>                     Traits;
typedef CGAL::Fixed_alpha_shape_vertex_base_3<Traits>                         Vb;
typedef CGAL::Fixed_alpha_shape_cell_base_3<Traits>                           Cb;
typedef CGAL::Triangulation_data_structure_3<Vb, Cb>                          Tds;
typedef CGAL::Regular_triangulation_3<Traits, Tds>                            Rt;
typedef CGAL::Fixed_alpha_shape_3<Rt>                                         Alpha_complex;

typedef SBL::GT::T_Union_of_balls_boundary_3_data_structure<Alpha_complex>    Boundary;
typedef SBL::GT::T_Union_of_balls_boundary_3_builder<Boundary, EK::FT>        Boundary_builder;

typedef SBL::GT::T_Union_of_balls_medial_axis_3_data_structure<Alpha_complex, MAK::FT> Medial_axis;

typedef SBL::GT::T_Union_of_balls_medial_axis_3_builder<Medial_axis>          Medial_axis_builder;

typedef K::Point_3                                                            Point_3;
typedef K::Sphere_3                                                           Sphere_3;
typedef std::vector<Sphere_3>                                                 Sphere_vector;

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
  Boundary_builder boundary_builder;
  boundary_builder(boundary);

  Medial_axis medial_axis(boundary);
  Medial_axis_builder medial_axis_builder;
  medial_axis_builder(medial_axis);

  std::ofstream out("medial_axis.vmd");
  SBL::IO::VMD_drawer drawer(out);

  std::vector<CGAL::Weighted_point<K::Point_3, K::FT> > maximal_spheres;
  for(Medial_axis::Vertex_iterator it = medial_axis.vertices_begin(); it != medial_axis.vertices_end(); it++)
    maximal_spheres.push_back(CGAL::Weighted_point<K::Point_3, K::FT>(K::Point_3(CGAL::to_double(it->get_maximal_sphere().center().x()),
										 CGAL::to_double(it->get_maximal_sphere().center().y()),
										 CGAL::to_double(it->get_maximal_sphere().center().z())),
								      CGAL::to_double(it->get_maximal_sphere().squared_radius())));
  drawer << std::make_pair("Maximal Spheres", std::make_pair(maximal_spheres.begin(), maximal_spheres.end()));

  drawer << std::make_pair("Medial Axis", &medial_axis);
  out.close();

  return 0;
 
}
