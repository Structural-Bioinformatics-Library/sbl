#include <iostream>
#include <fstream>

// #include "ABS-core/GT/Weighted_alpha_complex_extension_3.hpp"
#include "ABS-core/GT/Spherical_kernel_extension_3.hpp"
#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Regular_triangulation_euclidean_traits_3.h>
#include <CGAL/Regular_triangulation_3.h>
//serialization and archiving
#include "ABS-core/GT/IO/Regular_triangulation_3_serialized.hpp"
#include <boost/archive/xml_oarchive.hpp>

//Instantiation of the 3D weighted alpha-complex with CGAL, using
//rational number types.
typedef CGAL::Exact_predicates_exact_constructions_kernel                  K;
typedef CGAL::Regular_triangulation_euclidean_traits_3<K>                  RTraits_3;
typedef CGAL::Regular_triangulation_3<RTraits_3>                           Regular_triangulation_3_base;

//Traits class for serialized regular triangulation.
typedef GT::T_Regular_triangulation_3_serialized
<Regular_triangulation_3_base>                                             Regular_triangulation_3;

int main(int argc, char *argv[])
{
  Regular_triangulation_3 T;

  //Read 3D weighted point from an input file and insert them in the
  //regular triangulation.
  if(argc < 2) return -1;

  //read 3D weighted points from a file and insert them in the
  //regular triangulation.
  std::ifstream in(argv[1]);
  unsigned n; in >> n;
  for(unsigned i = 0; i < n; i++){
    K::Point_3 p; K::FT w; in >> p >> w;
    T.insert(CGAL::Weighted_point<K::Point_3, K::FT>(p, w));
  }
  in.close();
       
  //Store in a xml archive the serialized vertices of the regular triangulation.
  std::ofstream out("regular-triangulation.xml");
  boost::archive::xml_oarchive* xml = new boost::archive::xml_oarchive(out);
  *xml << make_nvp("Triangulation", T);
  delete xml;
  out.close();

  return 0;
}
