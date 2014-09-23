#include <iostream>
#include <fstream>

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Regular_triangulation_euclidean_traits_3.h>
#include <CGAL/Regular_triangulation_3.h>
#include <CGAL/Alpha_shape_3.h>
#include <SBL/IO/VMD_drawer.hpp>
#include <SBL/IO/Alpha_complex_3_VMD_draw.hpp>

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

  if(argc < 2) return -1;
  std::ifstream in(argv[1]);
  std::vector<CGAL::Weighted_point<K::Point_3, K::FT> > weighted_points;
  while(!in.eof())
    {
      CGAL::Weighted_point<K::Point_3, K::FT> wp;
      in >> wp;
      if(!in.eof())
	weighted_points.push_back(wp);
    }
  in.close();
  K::FT alpha = 0;
  if(argc > 2) 
    alpha = atof(argv[2]);
  Alpha_complex_3 A(weighted_points.begin(), weighted_points.end(), alpha);

  std::ofstream out("alpha_complex_3.vmd");
  SBL::IO::VMD_drawer drawer(out);

  drawer.make_new_molecule("Alpha-complex");
  drawer.set_graphics_transparent(true);
  drawer.set_graphics_color("blue");
  drawer << &A;
		   

  drawer.make_new_molecule("Dual");
  drawer.set_graphics_transparent(false);
  drawer.set_graphics_color("red");
  for(Alpha_complex_3::Finite_edges_iterator it = A.finite_edges_begin(); it != A.finite_edges_end(); it++)
    if(A.classify(*it) == Alpha_complex_3::INTERIOR)
      drawer << std::make_pair((const Alpha_complex_3*)&A, *it);
  // for(Alpha_complex_3::Finite_facets_iterator it = A.finite_facets_begin(); it != A.finite_facets_end(); it++)
  //   if(A.classify(*it) == Alpha_complex_3::INTERIOR)
  //     drawer << std::make_pair((const Alpha_complex_3*)&A, *it);

  return 0;
}
