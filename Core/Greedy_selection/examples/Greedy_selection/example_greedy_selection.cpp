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

#include "ABS-core/GT/Union_of_balls_volume_3.hpp"

#include "ABS-core/CADS/Greedy_selection.hpp"

#include "ABS-core/GT/Weighted_alpha_complex_extension_3.hpp"

using namespace GT;
using namespace CADS;

//3 possibilities for kernels

//-- inexact alpha-complex, exact spherical: epick / epeck
typedef CGAL::Exact_predicates_inexact_constructions_kernel K;
// typedef CGAL::Simple_cartesian<Interval_nt<false> >         K;


typedef CGAL::Regular_triangulation_euclidean_traits_3<K>   Traits;
typedef CGAL::Fixed_alpha_shape_vertex_base_3<Traits>       Vb;
typedef CGAL::Fixed_alpha_shape_cell_base_3<Traits>         Cb;
typedef CGAL::Triangulation_data_structure_3<Vb, Cb>        Tds;
typedef CGAL::Regular_triangulation_3<Traits, Tds>          Rt;
typedef CGAL::Fixed_alpha_shape_3<Rt>                       Alpha_complex;

typedef T_Union_of_balls_boundary_3_data_structure
<Alpha_complex>                                              Boundary;
typedef T_Union_of_balls_boundary_3_builder<Boundary>        Boundary_builder;

typedef T_Union_of_balls_medial_axis_3_data_structure<Alpha_complex, K::FT> Medial_axis;
typedef T_Union_of_balls_medial_axis_3_builder<Medial_axis> Medial_axis_builder;
//Volume

typedef CGAL::Algebraic_kernel_for_spheres_2_3<CGAL::Interval_nt<false> > AK;
typedef CGAL::Spherical_kernel_3<CGAL::Simple_cartesian<CGAL::Interval_nt<false> >, AK > SK;
typedef T_Union_of_balls_volume_3<Alpha_complex, SK>        Union_of_balls_volume_3;

typedef K::Point_3                                          Point_3;
typedef K::Sphere_3                                         Sphere_3;
typedef std::vector<Sphere_3>                               Sphere_vector;




//Selection

struct Is_intersecting
{
  bool operator()(Medial_axis::Vertex_handle u, Medial_axis::Vertex_handle v)const
  {
    return CGAL::do_intersect(u->get_maximal_sphere(), v->get_maximal_sphere());
  }
};

struct Get_volume
{
  typedef CGAL::Interval_nt<false> FT;
  FT operator()(Medial_axis::Vertex_handle v)const
  {
    std::list<Sphere_3> spheres;
    spheres.push_back(CGAL::Cartesian_converter<Medial_axis::Delaunay_triangulation_3::Geom_traits,
		      K>()(v->get_maximal_sphere()));
    Union_of_balls_volume_3 volume(spheres.begin(), spheres.end(), 0);
    return volume.volume();
  }
  template <class InputIterator>
  FT operator()(InputIterator begin, InputIterator end)const
  {
    std::list<Sphere_3> spheres;
    for(InputIterator it = begin; it != end; it++)
    spheres.push_back(CGAL::Cartesian_converter<Medial_axis::Delaunay_triangulation_3::Geom_traits,
		      K>()((*it)->get_maximal_sphere()));
    Union_of_balls_volume_3 volume(spheres.begin(), spheres.end(), 0);
    return volume.volume();
  }
};

typedef T_Greedy_selection<Medial_axis::Vertex_handle, Get_volume> Greedy_selection;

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
      spheres.push_back(Sphere_3(Point_3(x, y, z), (r+1.4)*(r+1.4)));
    }
  in.close();

  Boundary boundary(spheres.begin(), spheres.end());
  Boundary_builder b_builder;
  b_builder(boundary);

  T_Weighted_alpha_complex_extension_3<Alpha_complex>::T_Get_Betti_numbers<>
    Betti;
  boost::tuple<unsigned, unsigned, unsigned> numbers = Betti(boundary.get_alpha_complex());
  std::cout << "Betti numbers: " 
	    << numbers.get<0>() << " " << numbers.get<1>() << " " << numbers.get<2>() << std::endl;
  std::cout << "number of boundary points: " << std::distance(boundary.vertices_begin(), boundary.vertices_end()) << std::endl;
  std::cout << "number of boundary points: " << boundary.size_of_vertices() << std::endl;
  
  Medial_axis medial_axis(boundary);
  std::cout << "number of boundary points: " << medial_axis.get_Delaunay_triangulation().number_of_vertices() << std::endl;
  std::cout << "number of Delaunay cells: " << medial_axis.get_Delaunay_triangulation().number_of_cells() << std::endl;
  std::cout << "number of finite Delaunay cells: " << medial_axis.get_Delaunay_triangulation().number_of_finite_cells() << std::endl;
  Medial_axis_builder ma_builder;
  ma_builder(medial_axis);
  std::cout << "number of medial axis vertices: " << medial_axis.size_of_vertices() << std::endl;

  std::vector<Medial_axis::Vertex_handle> vertices;
  for(Medial_axis::Vertex_iterator it = medial_axis.vertices_begin();
       it != medial_axis.vertices_end(); it++)
    vertices.push_back(it);
  std::cout << "Constructing preselection" << std::endl;
  Greedy_selection selector(vertices.begin(), vertices.end(), Is_intersecting());
  std::vector<Medial_axis::Vertex_handle> selection;
  std::cout << "Starting selection" << std::endl;
  for(unsigned i = 0; i < 20; i++)
    {
      selection.push_back(selector());
      std::cout << "Selected: " 
		<< selection.back()->get_maximal_sphere().center() << " "
		<< selection.back()->get_maximal_sphere().squared_radius() << std::endl;
    }

  std::cout << "Number of ccs in selection: " 
	    << selector.number_of_connected_components_in_selection() << std::endl;
  return 0;
}
