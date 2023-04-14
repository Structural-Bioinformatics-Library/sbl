#include <iostream>
#include <fstream>

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Regular_triangulation_3.h>
#include <CGAL/Alpha_shape_3.h>

#include <SBL/IO/VMD_viewer.hpp>
#include <SBL/IO/Alpha_complex_3_molecular_view.hpp>

//Instantiation of the 3D weighted alpha-complex with CGAL, using rational number types.
typedef CGAL::Exact_predicates_inexact_constructions_kernel K;
typedef CGAL::Alpha_shape_cell_base_3<K, CGAL::Regular_triangulation_cell_base_3<K> > Cb;
typedef CGAL::Alpha_shape_vertex_base_3<K, CGAL::Regular_triangulation_vertex_base_3<K>> Vb;
typedef CGAL::Triangulation_data_structure_3<Vb, Cb> Tds;
typedef CGAL::Regular_triangulation_3<K, Tds> Regular_triangulation_3;
typedef CGAL::Alpha_shape_3<Regular_triangulation_3> Alpha_complex_3;

int main(int argc, char *argv[])
{
  if(argc < 1 || argc > 2) {
    return -1;
  }

  std::ifstream in(argv[1]);

  if (!in.is_open()) {
    return -1;
  }

  std::vector<CGAL::Weighted_point_3<K> > weighted_points;
  while (!in.eof()) {
    CGAL::Weighted_point_3<K> wp;
    in >> wp;
    if (in.eof()) {
      continue;
    }
    weighted_points.push_back(wp);
  }
  in.close();

  K::FT alpha = 0;
  if (argc > 2) {
    alpha = atof(argv[2]);
  }

  Alpha_complex_3 A(weighted_points.begin(), weighted_points.end(), alpha);
  //by default, it retains only the regular components
  A.set_mode(Alpha_complex_3::GENERAL);

  std::ofstream out("alpha_complex_3.vmd");
  SBL::IO::VMD_viewer viewer(out);

  viewer.make_new_molecule("Balls");
  viewer.set_graphics_transparent(true);
  viewer.set_graphics_color("blue");
  viewer << std::make_pair(A.finite_vertices_begin(), A.finite_vertices_end());
  viewer.make_new_molecule("Alpha-complex");
  viewer.set_graphics_transparent(false);
  viewer.set_graphics_color("red");
  viewer << &A;
  viewer.set_graphics_transparent(true);
  viewer.set_graphics_color("green");
  for (Alpha_complex_3::Finite_edges_iterator it = A.finite_edges_begin(); it != A.finite_edges_end(); ++it) {
    if (A.classify(*it) != Alpha_complex_3::EXTERIOR) {
      viewer << std::make_pair((const Alpha_complex_3*)&A, *it);
    }
  }
  for(Alpha_complex_3::Finite_facets_iterator it = A.finite_facets_begin(); it != A.finite_facets_end(); it++) {
    if(A.classify(*it) != Alpha_complex_3::EXTERIOR) {
      viewer << std::make_pair((const Alpha_complex_3*)&A, *it);
    }
  }

  return 0;
}
