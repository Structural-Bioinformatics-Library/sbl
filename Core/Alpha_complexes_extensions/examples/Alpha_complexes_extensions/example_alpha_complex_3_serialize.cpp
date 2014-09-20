#include <iostream>
#include <fstream>

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Regular_triangulation_euclidean_traits_3.h>
#include <CGAL/Regular_triangulation_3.h>
#include <CGAL/Alpha_shape_3.h>
#include <SBL/IO/Alpha_complex_3_serialize.hpp>
#include <boost/archive/xml_oarchive.hpp>
#include <boost/serialization/list.hpp>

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
  unsigned n; in >> n;
  for(unsigned i = 0; i < n; i++){
    K::Point_3 p; K::FT w; in >> p >> w;
    weighted_points.push_back(CGAL::Weighted_point<K::Point_3, K::FT>(p, (w+1.4)*(w+1.4)));
  }
  in.close();
  Alpha_complex_3 A(weighted_points.begin(), weighted_points.end());

  std::ofstream out("alpha_complex_3.xml");
  boost::archive::xml_oarchive* ar = new boost::archive::xml_oarchive(out);
  std::list<Alpha_complex_3::Vertex> vertices(A.finite_vertices_begin(), A.finite_vertices_end());
  *ar << boost::serialization::make_nvp("alpha-complex", vertices);
  delete ar;
  out.close();

  return 0;
}
