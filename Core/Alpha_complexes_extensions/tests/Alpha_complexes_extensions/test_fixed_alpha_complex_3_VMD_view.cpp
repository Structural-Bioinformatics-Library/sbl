#include <iostream>
#include <fstream>

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Regular_triangulation_euclidean_traits_3.h>
#include <CGAL/Regular_triangulation_3.h>
#include <CGAL/Fixed_alpha_shape_vertex_base_3.h>
#include <CGAL/Fixed_alpha_shape_cell_base_3.h>
#include <CGAL/Fixed_alpha_shape_3.h>
#include <SBL/IO/VMD_viewer.hpp>
#include <SBL/IO/Alpha_complex_3_molecular_view.hpp>

//Instantiation of the 3D weighted alpha-complex with CGAL, using
//rational number types.
typedef CGAL::Exact_predicates_inexact_constructions_kernel                K;
typedef CGAL::Regular_triangulation_euclidean_traits_3<K>                  RTraits;
typedef CGAL::Fixed_alpha_shape_cell_base_3<RTraits, CGAL::Regular_triangulation_cell_base_3<RTraits> >                             Cb;
typedef CGAL::Fixed_alpha_shape_vertex_base_3<RTraits>                     Vb;
typedef CGAL::Triangulation_data_structure_3<Vb, Cb>                       Tds;
typedef CGAL::Regular_triangulation_3<RTraits, Tds>                        Regular_triangulation_3;
typedef CGAL::Fixed_alpha_shape_3<Regular_triangulation_3>                 Alpha_complex_3;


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
  Alpha_complex_3 A(weighted_points.begin(), weighted_points.end());

  std::ofstream out("alpha_complex_3.vmd");
  SBL::IO::VMD_viewer viewer(out);

  viewer.set_graphics_transparent(false);
  viewer.set_graphics_color("green");
  viewer << std::make_pair("Alpha-complex", &A);
		   
  viewer.set_graphics_transparent(true);
  viewer.set_graphics_color("blue");
  for(Alpha_complex_3::Finite_edges_iterator it = A.finite_edges_begin(); it != A.finite_edges_end(); it++)
    if(A.classify(*it) != Alpha_complex_3::EXTERIOR)
      viewer << std::make_pair((const Alpha_complex_3*)&A, *it);
  for(Alpha_complex_3::Finite_facets_iterator it = A.finite_facets_begin(); it != A.finite_facets_end(); it++)
    if(A.classify(*it) != Alpha_complex_3::EXTERIOR)
      viewer << std::make_pair((const Alpha_complex_3*)&A, *it);

  return 0;
}
