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
#include <SBL/IO/Union_of_balls_medial_axis_3_VMD_draw.hpp>

#warning("td: medial axis does not work well in exact mode: find a way !")
//3 possibilities for kernels

//-- inexact alpha-complex, exact spherical: epick / epeck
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
//when inexact, builder number type should remain exact:
//typedef SBL::GT::T_Union_of_balls_boundary_3_builder<Boundary>                Boundary_builder;
typedef SBL::GT::T_Union_of_balls_boundary_3_builder<Boundary, EK::FT>         Boundary_builder;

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

  std::vector<Alpha_complex::Facet> facets;
  boundary.get_alpha_complex().get_alpha_shape_facets(std::back_inserter(facets), Alpha_complex::REGULAR);
  std::cout << "number of regular faces: " << facets.size() << std::endl;
  facets.clear();
  boundary.get_alpha_complex().get_alpha_shape_facets(std::back_inserter(facets), Alpha_complex::INTERIOR);
  std::cout << "number of interior faces: " << facets.size() << std::endl;

  std::cout << "number of vertices: " << boundary.size_of_vertices() << std::endl;
  std::cout << "number of c.c. of faces: " 
	    << boundary.get_number_of_connected_components_of_faces() << std::endl;
  unsigned nb_holes = 0;
  for(Boundary::Face_iterator it = boundary.faces_begin(); it != boundary.faces_end(); it++)
    nb_holes += boundary.get_number_of_holes(it);
  std::cout << "total number of holes: " << nb_holes << std::endl;

  Medial_axis medial_axis(boundary);
  std::cout << "number of finite vertices in Voronoi diagram: " << medial_axis.get_Delaunay_triangulation().number_of_finite_cells() << std::endl;
  std::cout << "number of vertices in Voronoi diagram: " << medial_axis.get_Delaunay_triangulation().number_of_cells() << std::endl;
  std::cout << "number of edges in Voronoi diagram: " << medial_axis.get_Delaunay_triangulation().number_of_finite_facets() << std::endl;
  std::cout << "number of facets in Voronoi diagram: " << medial_axis.get_Delaunay_triangulation().number_of_finite_edges() << std::endl;
  Medial_axis_builder medial_axis_builder;
  medial_axis_builder(medial_axis);
  std::cout << "number of vertices in medial axis: " << medial_axis.size_of_vertices() << std::endl;
  std::cout << "number of halfedges in medial axis: " << medial_axis.size_of_halfedges() << std::endl;
  std::cout << "number of faces in medial axis: " << medial_axis.size_of_faces() << std::endl;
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
