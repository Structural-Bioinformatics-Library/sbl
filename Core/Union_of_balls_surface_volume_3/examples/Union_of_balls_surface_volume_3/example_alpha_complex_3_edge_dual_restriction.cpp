//Output
#include <iostream>
#include <fstream>

//CGAL alpha complex
#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Regular_triangulation_euclidean_traits_3.h>
#include <CGAL/Regular_triangulation_3.h>
 #include <CGAL/Fixed_alpha_shape_vertex_base_3.h>
 #include <CGAL/Fixed_alpha_shape_cell_base_3.h>
 #include <CGAL/Fixed_alpha_shape_3.h>

#include <CGAL/Spherical_kernel_3.h>
#include <CGAL/Algebraic_kernel_for_spheres_2_3.h>

#include <CGAL/Simple_cartesian.h>
#include <CGAL/Interval_nt.h>

#include "ABS-core/GT/Alpha_complex_3_edge_dual_restriction.hpp"
#define NO_VORLUME_DEBUG
#include <CGVOL/Volume_in_power.h>

//typedef CGAL::Simple_cartesian<CGAL::Gmpq >                   K;
//typedef CGAL::Simple_cartesian<CGAL::Interval_nt<false> >                   K;
typedef CGAL::Exact_predicates_inexact_constructions_kernel   K;
typedef CGAL::Simple_cartesian<CGAL::Interval_nt<false> >     K_output;

typedef CGAL::Algebraic_kernel_for_spheres_2_3<K_output::FT>     AK;
typedef CGAL::Spherical_kernel_3<K_output, AK>                   SK;
//typedef CGAL::Exact_spherical_kernel_3                           SK;

typedef CGAL::Regular_triangulation_euclidean_traits_3<K>   Traits;
 typedef CGAL::Fixed_alpha_shape_vertex_base_3<Traits>      Vb;
 typedef CGAL::Fixed_alpha_shape_cell_base_3<Traits>        Cb;
typedef CGAL::Triangulation_data_structure_3<Vb, Cb>        Tds;
typedef CGAL::Regular_triangulation_3<Traits, Tds>          Rt;
 typedef CGAL::Fixed_alpha_shape_3<Rt>                      Alpha_complex;

typedef K::Point_3                                          Point_3;
typedef CGAL::Weighted_point<Point_3, K::FT>                Weighted_point;
typedef std::vector<Weighted_point>                         Weighted_point_vector;

typedef GT::T_Alpha_complex_3_edge_dual_restriction
<Alpha_complex, SK, K_output>                               Edge_dual_restriction;
typedef std::vector<Edge_dual_restriction>                  Restrictions;

int main(int argc, char *argv[])
{
  CGAL::Timer t;

  std::ifstream in(argv[1]);
  if(!in.is_open())
    return -1;
  Rt T;
  std::vector<CGVOL::Weighted_point> wps;
  t.start();
  while(!in.eof())
    {
      double x, y, z, r;
      in >> x >> y >> z >> r;
      if(in.eof())
	continue;
      T.insert(Weighted_point(Point_3(x, y, z), r*r));
      wps.push_back(CGVOL::Weighted_point(CGVOL::Weighted_point::Point(x, y, z), r*r));
    }
  in.close();
  Alpha_complex A(T);
  Restrictions R;
  for(Alpha_complex::Finite_edges_iterator 
	it = A.finite_edges_begin(); it != A.finite_edges_end(); it++)
    if(A.classify(*it) != Alpha_complex::EXTERIOR)
      R.push_back(Edge_dual_restriction(A, *it));


  K_output::FT area = 0;
  for(unsigned i = 0; i < R.size(); i++)
   {
     K_output::FT a = R[i].area();
     // std::cout << "is full circle ? : " << R[i].is_full_circle() << std::endl;
     // std::cout << "number of boundary edges: " << std::distance(R[i].boundary_edges_begin(),
     // 								R[i].boundary_edges_end()) << std::endl;
     // std::cout << "area of restriction : " << a << std::endl;
     area += a;
   }

  t.stop();
  std::cout << "Mine took " << t.time() << " seconds." << std::endl;
    
  std::cout << "Mine Restrictions area: " << area << std::endl;

  t.start();
  t.reset();
  std::cout << "Total volume:" <<CGVOL::volume_of_union_of_balls(wps.begin(), wps.end()) << std::endl;
  t.stop();
  std::cout << "Vorlume took " << t.time() << " seconds." << std::endl;

  return 0;
}
