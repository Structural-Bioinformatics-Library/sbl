#include <iostream>
#include <fstream>

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Regular_triangulation_euclidean_traits_3.h>
#include <CGAL/Regular_triangulation_3.h>
#include <CGAL/Alpha_shape_3.h>
#include <SBL/IO/VMD_drawer.hpp>
#include <SBL/IO/Alpha_complex_3_VMD_draw.hpp>
//always to put after


//Instantiation of the 3D weighted alpha-complex with CGAL, using
//rational number types.
typedef CGAL::Exact_predicates_inexact_constructions_kernel                K;
typedef CGAL::Regular_triangulation_euclidean_traits_3<K>                  RTraits_3;
typedef CGAL::Alpha_shape_cell_base_3<RTraits_3>                           Cb;
typedef CGAL::Alpha_shape_vertex_base_3<RTraits_3>                         Vb;
typedef CGAL::Triangulation_data_structure_3<Vb, Cb>                       Tds;
typedef CGAL::Regular_triangulation_3<RTraits_3, Tds>                      Regular_triangulation_3;
typedef CGAL::Alpha_shape_3<Regular_triangulation_3>                       Alpha_complex_3;


int main(int argc, char *argv[])
{

  //Read 3D weighted point from an input file and insert them in the
  //regular triangulation.
  if(argc < 2) return -1;

  //read 3D weighted points from a file and insert them in the
  //regular triangulation.
  std::ifstream in(argv[1]);
  std::vector<CGAL::Weighted_point<K::Point_3, K::FT> > weighted_points;
  unsigned n; in >> n;
  for(unsigned i = 0; i < n; i++){
    K::Point_3 p; K::FT w; in >> p >> w;
    weighted_points.push_back(CGAL::Weighted_point<K::Point_3, K::FT>(p, (w+1.4)*(w+1.4)));
  }
  in.close();
  Alpha_complex_3 A(weighted_points.begin(), weighted_points.end());
  std::cout << "number of vertices: "  << A.number_of_vertices() << std::endl;
  std::cout << "number of edges: "  << A.number_of_finite_edges() << std::endl;
  std::cout << "number of facets: "  << A.number_of_finite_facets() << std::endl;
  std::cout << "number of cells: "  << A.number_of_finite_cells() << std::endl;

  std::ofstream out("test.vmd");
  SBL::IO::VMD_drawer drawer(out);

  drawer.set_transparent(true);
  drawer.set_color_id(0);
  drawer << std::make_pair("Alpha-Complex Vertices", std::make_pair(A.finite_vertices_begin(), A.finite_vertices_end()));
			   
  drawer.set_transparent(false);
  drawer.set_color_id(1);
  drawer << std::make_pair("Alpha-Complex Edges", std::make_pair(A.finite_edges_begin(), A.finite_edges_end()));

  drawer.set_transparent(false);
  drawer.set_color_id(2);
  drawer << std::make_pair("Alpha-Complex Facets", std::make_pair(A.finite_facets_begin(), A.finite_facets_end()));

  drawer.set_transparent(false);
  drawer.set_color_id(0);
  drawer << std::make_pair("Alpha-complex", &A);




  return 0;
}
