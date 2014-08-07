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

#include <CGAL/Simple_cartesian.h>
#include <CGAL/Interval_nt.h>

#include <SBL/GT/Union_of_balls_volume_3.hpp>

#define NO_VORLUME_DEBUG
#include <CGVOL/Volume_in_power.h>

//typedef CGAL::Simple_cartesian<CGAL::Gmpq>   K;
//typedef CGAL::Simple_cartesian<double>   K;
//typedef CGAL::Exact_predicates_exact_constructions_kernel   K;
typedef CGAL::Exact_predicates_inexact_constructions_kernel   K;
//typedef CGAL::Simple_cartesian<CGAL::Interval_nt<false> >   K;
typedef CGAL::Simple_cartesian<CGAL::Interval_nt<false> >     K_output;

typedef CGAL::Algebraic_kernel_for_spheres_2_3<K_output::FT>     AK;
typedef CGAL::Spherical_kernel_3<K_output, AK>                   SK;
//typedef CGAL::Exact_spherical_kernel_3                           SK;

typedef CGAL::Regular_triangulation_euclidean_traits_3<K>         Traits;
typedef CGAL::Fixed_alpha_shape_vertex_base_3<Traits>              Vb;
typedef CGAL::Fixed_alpha_shape_cell_base_3<Traits>                Cb;
typedef CGAL::Triangulation_data_structure_3<Vb, Cb>               Tds;
typedef CGAL::Regular_triangulation_3<Traits, Tds>                 Rt;
typedef CGAL::Fixed_alpha_shape_3<Rt>                              Alpha_complex;

typedef K::Point_3                                          Point_3;
typedef CGAL::Weighted_point<Point_3, K::FT>                Weighted_point;
typedef std::vector<Weighted_point>                         Weighted_point_vector;

typedef SBL::GT::T_Union_of_balls_volume_3<Alpha_complex, SK> Union_of_balls_volume_3;

struct CGVOL_config 
{
  static const CGVOL::Output_select os = CGVOL::INTERVAL_ADVANCED;
  static const CGVOL::Computation_level cl = CGVOL::FASTER;
};

//todo: clean the code again 
 
//todo: look at protected for faster computation: possibly, too many switch with rounding modes 
 
//todo: results are correct, but less precise only in faster computation than original
//version, and a lot slower (10 times)... check that.
 
//todo: generalize to Alpha Complex in General.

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
  Union_of_balls_volume_3 get_volume(A);
  t.stop();
  std::cout << "Mine took " << t.time() << " seconds." << std::endl;
  std::cout << "Total volume: " << get_volume.volume() << std::endl;
  std::cout << "Total exposed area: " << get_volume.area() << std::endl;

  t.reset();
  t.start();
  CGVOL::Volume_of_restricted_balls<CGVOL_config> vorlume(wps.begin(), wps.end());
  t.stop();
  std::cout << "Vorlume took " << t.time() << " seconds." << std::endl;
  CGAL::Interval_nt<false> vorlume_vol = 0;
  CGAL::Interval_nt<false> vorlume_area = 0;
  for(unsigned i = 0; i < wps.size(); i++)
    {
      vorlume_vol += vorlume(i).get<0>();
      vorlume_area += vorlume(i).get<1>();
    }
  std::cout << "Total volume from vorlume:" << vorlume_vol << std::endl;
  std::cout << "Total area from vorlume:" << vorlume_area << std::endl;
  return 0;
}
