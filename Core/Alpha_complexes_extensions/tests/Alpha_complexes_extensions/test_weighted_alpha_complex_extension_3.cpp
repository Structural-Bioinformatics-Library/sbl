#include <iostream>
#include <fstream>

#include "ABS-core/GT/Weighted_alpha_complex_extension_3.hpp"
#include "ABS-core/GT/Spherical_kernel_extension_3.hpp"
#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Regular_triangulation_euclidean_traits_3.h>
#include <CGAL/Regular_triangulation_3.h>
#include <CGAL/Alpha_shape_3.h>
#include <CGAL/Spherical_kernel_3.h>
#include <CGAL/Algebraic_kernel_for_spheres_2_3.h>
//serialization and archiving
#include "ABS-core/GT/IO/Regular_triangulation_3_serialization_output_traits.hpp"
#include <boost/archive/xml_oarchive.hpp>

typedef CGAL::Exact_predicates_exact_constructions_kernel                  K;
typedef CGAL::Regular_triangulation_euclidean_traits_3<K>                  RTraits_3;
typedef CGAL::Alpha_shape_cell_base_3<RTraits_3>                           Cb;
typedef CGAL::Alpha_shape_vertex_base_3<RTraits_3>                         Vb;
typedef CGAL::Triangulation_data_structure_3<Vb, Cb>                       Tds;
typedef CGAL::Regular_triangulation_3<RTraits_3, Tds>                      Triangulation_3;
typedef CGAL::Alpha_shape_3<Triangulation_3>                               Alpha_complex_3;
typedef GT::T_Weighted_alpha_complex_extension_3<Alpha_complex_3>          Alpha_complex_extension;

typedef CGAL::Algebraic_kernel_for_spheres_2_3<K::RT>                      AK;
typedef CGAL::Spherical_kernel_3<K, AK>                                    Spherical_kernel;
typedef GT::T_Spherical_kernel_extension_3<Spherical_kernel>               Spherical_kernel_extension;

typedef Alpha_complex_extension::
T_Is_counter_clockwise_oriented<Spherical_kernel_extension>                Is_counter_clockwise_oriented;

typedef GT::T_Regular_triangulation_3_serialization_output_traits<Alpha_complex_3> TS_traits;
typedef TS_traits::Regular_triangulation_3_vertex_serialization_output Regular_triangulation_3_vertex_serialization_output;


int main(int argc, char *argv[])
{
  if(argc < 2)
    return -1;

  Triangulation_3 T;
  //read 3D points from a file
  std::ifstream in(argv[1]);
  unsigned n;
  in >> n;
  for(unsigned i = 0; i < n; i++)
    {
      K::Point_3 p;
      K::FT      w;
      in >> p >> w;
      T.insert(CGAL::Weighted_point<K::Point_3, K::FT>(p, w));
    }

  in.close();
  Alpha_complex_3 A(T);

  Is_counter_clockwise_oriented is_ccw;
  for(Alpha_complex_3::Finite_cells_iterator it = A.finite_cells_begin();
      it != A.finite_cells_end(); it++)
    if(A.classify(Alpha_complex_3::Facet(it, 3)) == Alpha_complex_3::SINGULAR ||
       A.classify(Alpha_complex_3::Facet(it, 3)) == Alpha_complex_3::REGULAR)
      {
	std::cout << "The circular arc is ccw oriented ? " << is_ccw(it, 0, 1, 2, A)<< std::endl;
	std::cout << "Its opposite circular arc is ccw oriented ? " << is_ccw(it, 1, 0, 2, A)<< std::endl;
      }
 
  std::ofstream out("delaunay.xml");
  boost::archive::xml_oarchive* xml = new boost::archive::xml_oarchive(out);
  for(Alpha_complex_3::Finite_vertices_iterator it = T.finite_vertices_begin();
      it != T.finite_vertices_end(); it++)
    {
      Regular_triangulation_3_vertex_serialization_output vs(it);
      *xml << boost::serialization::make_nvp("vertex", vs);
    }
  delete xml;
  out.close();

  return 0;
}
