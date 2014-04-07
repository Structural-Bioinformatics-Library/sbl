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
#include "ABS-core/GT/IO/Weighted_alpha_complex_3_serialized.hpp"
#include <boost/archive/xml_oarchive.hpp>

//Instantiation of the 3D weighted alpha-complex with CGAL, using
//rational number types.
typedef CGAL::Exact_predicates_exact_constructions_kernel                  K;
typedef CGAL::Regular_triangulation_euclidean_traits_3<K>                  RTraits_3;
typedef CGAL::Alpha_shape_cell_base_3<RTraits_3>                           Cb;
typedef CGAL::Alpha_shape_vertex_base_3<RTraits_3>                         Vb;
typedef CGAL::Triangulation_data_structure_3<Vb, Cb>                       Tds;
typedef CGAL::Regular_triangulation_3<RTraits_3, Tds>                      Regular_triangulation_3;
typedef CGAL::Alpha_shape_3<Regular_triangulation_3>                       Alpha_complex_3_base;
typedef GT::T_Weighted_alpha_complex_3_serialized<Alpha_complex_3_base>    Alpha_complex_3;

//Extension for the 3D weighted alpha-complex.
typedef GT::T_Weighted_alpha_complex_extension_3<Alpha_complex_3>          Alpha_complex_extension;

//Instantiation of the Is_counter_clockwise_oriented predicate using
//the spherical kernel.
typedef Alpha_complex_extension::Is_counter_clockwise_oriented             Is_counter_clockwise_oriented;
typedef Alpha_complex_extension::T_Get_Betti_numbers<>                     Get_Betti_numbers;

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
       
  Get_Betti_numbers Betti;
  boost::tuple<unsigned, unsigned, unsigned> numbers = Betti(A);
  std::cout << "Betti numbers: " 
	    << numbers.get<0>() << " " << numbers.get<1>() << " " << numbers.get<2>() << std::endl;

  //For each finite cell of the regular triangulation, if a bounding
  //facet (here, the one opposite to the vertex of index 3) is in the
  //weighted alpha-complex and is singular or regular, check that this
  //facet is ccw oriented.
  Is_counter_clockwise_oriented is_ccw;
  for(Alpha_complex_3::Finite_cells_iterator it = A.finite_cells_begin();
      it != A.finite_cells_end(); it++)
    if(A.classify(Alpha_complex_3::Facet(it, 3)) == Alpha_complex_3::SINGULAR ||
       A.classify(Alpha_complex_3::Facet(it, 3)) == Alpha_complex_3::REGULAR)
      std::cout << "The circular arc is ccw oriented ? " 
		<< is_ccw(it->vertex(0), it->vertex(1), it->vertex(2), it->vertex(3), A) << " " 
		<< is_ccw(it->vertex(1), it->vertex(0), it->vertex(2), it->vertex(3), A) << std::endl;

  //Store in a xml archive the serialized vertices of the regular triangulation.
  std::ofstream out("weighted-alpha-complex.xml");
  boost::archive::xml_oarchive* xml = new boost::archive::xml_oarchive(out);
  *xml << boost::serialization::make_nvp("weighted-alpha-complex", A);
  delete xml;
  out.close();

  return 0;
}
