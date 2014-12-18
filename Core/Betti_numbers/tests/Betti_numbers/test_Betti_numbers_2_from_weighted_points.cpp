#include <iostream>
#include <fstream>

#include <SBL/GT/Betti_numbers_2.hpp>
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Regular_triangulation_euclidean_traits_3.h>
#include <CGAL/Regular_triangulation_3.h>
#include <CGAL/Alpha_shape_3.h>

//Instantiation of the 3D weighted alpha-complex with CGAL, using
//rational number types.
typedef CGAL::Exact_predicates_inexact_constructions_kernel                K;
typedef CGAL::Regular_triangulation_euclidean_traits_3<K>                  RTraits_3;
typedef CGAL::Alpha_shape_cell_base_3<RTraits_3>                           Cb;
typedef CGAL::Alpha_shape_vertex_base_3<RTraits_3>                         Vb;
typedef CGAL::Triangulation_data_structure_3<Vb, Cb>                       Tds;
typedef CGAL::Regular_triangulation_3<RTraits_3, Tds>                      Regular_triangulation_3;
typedef CGAL::Alpha_shape_3<Regular_triangulation_3>                       Alpha_complex_3;
typedef SBL::GT::T_Betti_numbers_2<Alpha_complex_3>                        Betti_numbers_2;

int main(int argc, char *argv[])
{

  if(argc < 2) return -1;

  std::ifstream in(argv[1]);
  std::vector<CGAL::Weighted_point<K::Point_3, K::FT> > weighted_points;
  while(!in.eof())
    {
      CGAL::Weighted_point<K::Point_3, K::FT> wp; in >> wp;
      if(!in.eof())
	weighted_points.push_back(wp);
    }
  in.close();
  
  Betti_numbers_2 betti;
  Betti_numbers_2::result_type res = betti(weighted_points.begin(), weighted_points.end());
  std::cout << "Number of input spheres: " << weighted_points.size() << std::endl;
  std::cout << "Betti numbers: " 
	    << res.get<0>() << " " << res.get<1>() << " " << res.get<2>() << std::endl;
  
  return 0;
}
