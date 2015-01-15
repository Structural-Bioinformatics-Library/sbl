#include <iostream>
#include <fstream>

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Regular_triangulation_euclidean_traits_3.h>
#include <CGAL/Regular_triangulation_3.h>
#include <CGAL/Alpha_shape_3.h>
#include <SBL/IO/VMD_drawer.hpp>
#include <SBL/IO/Alpha_complex_3_molecular_draw.hpp>

//Instantiation of the 3D weighted alpha-complex with CGAL, using
//rational number types.
typedef CGAL::Exact_predicates_inexact_constructions_kernel                K;
typedef CGAL::Regular_triangulation_euclidean_traits_3<K>                  RTraits;
typedef CGAL::Alpha_shape_cell_base_3<RTraits>                             Cb;
typedef CGAL::Alpha_shape_vertex_base_3<RTraits>                           Vb;
typedef CGAL::Triangulation_data_structure_3<Vb, Cb>                       Tds;
typedef CGAL::Regular_triangulation_3<RTraits, Tds>                        Regular_triangulation_3;
typedef CGAL::Alpha_shape_3<Regular_triangulation_3>                       Alpha_complex_3;


int main(int argc, char *argv[])
{
  std::ifstream in(argv[1]);
  if(!in.is_open()) return -1;

  std::vector<CGAL::Weighted_point<K::Point_3, K::FT> > weighted_points;
  while(!in.eof())
    {
      double x, y, z, r;
      in >> x >> y >> z >> r;
      if(in.eof())
	continue;
      weighted_points.push_back(CGAL::Weighted_point<K::Point_3, K::FT>(K::Point_3(x, y, z), r*r));
    }
  in.close();

  K::FT alpha = 0;
  if(argc > 2) 
    alpha = atof(argv[2]);
  Alpha_complex_3 A(weighted_points.begin(), weighted_points.end(), alpha);
  //by default, it retains only the regular components
  A.set_mode(Alpha_complex_3::GENERAL);

  std::ofstream out("alpha_complex_3.vmd");
  SBL::IO::VMD_drawer drawer(out);

  drawer.set_added_radius(CGAL::sqrt(CGAL::to_double(alpha)));
  drawer.make_new_molecule("Balls");
  drawer.set_graphics_transparent(true);
  drawer.set_graphics_color("blue");
  drawer << std::make_pair(A.finite_vertices_begin(), A.finite_vertices_end());
  drawer.make_new_molecule("Alpha-complex");
  drawer.set_graphics_transparent(false);
  drawer.set_graphics_color("red");
  drawer << &A;
  return 0;
}
