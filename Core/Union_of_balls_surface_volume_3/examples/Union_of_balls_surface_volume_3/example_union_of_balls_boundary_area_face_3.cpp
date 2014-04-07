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

#include "ABS-core/GT/Union_of_balls_boundary_3_data_structure.hpp"
#include "ABS-core/GT/Union_of_balls_boundary_3_builder.hpp"

#include <CGAL/Spherical_kernel_3.h>
#include <CGAL/Algebraic_kernel_for_spheres_2_3.h>

#include <CGAL/Simple_cartesian.h>
#include <CGAL/Interval_nt.h>

#include "ABS-core/GT/Union_of_balls_boundary_area_face_3.hpp"

#include "CGVOL/Volume_in_power.h"

//what is working for now:
//CGAL::Simple_cartesian<CGAL::Gmpq> for K and SK
//CGAL::Exact_predicates_exact_constructions_kernel for K and SK
//CGAL::Simple_cartesian<CGAL::Interval_nt<false> > for K and SK COMPILING BUT ISSUES WHEN RUNNING
//CGAL::Simple_cartesian<double> for K and SK in Release mode only

//Epick vs CGAL::Simple_cartesian<CGAL::Gmpq>
//Epick vs Epeck

//what has to work:
//interval for K and exact for SK

//typedef CGAL::Simple_cartesian<CGAL::Gmpq>                    K;
typedef CGAL::Exact_predicates_inexact_constructions_kernel   K;
typedef CGAL::Simple_cartesian<CGAL::Interval_nt<false> >     K_output;
typedef CGAL::Algebraic_kernel_for_spheres_2_3< K_output::FT> AK;
typedef CGAL::Spherical_kernel_3<K_output, AK>                SK;
//typedef CGAL::Exact_spherical_kernel_3                 SK;


typedef CGAL::Regular_triangulation_euclidean_traits_3<K>   Traits;
 typedef CGAL::Fixed_alpha_shape_vertex_base_3<Traits>       Vb;
 typedef CGAL::Fixed_alpha_shape_cell_base_3<Traits>         Cb;
typedef CGAL::Triangulation_data_structure_3<Vb, Cb>        Tds;
typedef CGAL::Regular_triangulation_3<Traits, Tds>          Rt;
 typedef CGAL::Fixed_alpha_shape_3<Rt>                       Alpha_complex;

typedef GT::T_Union_of_balls_boundary_3_data_structure
<Alpha_complex>                                             UBB_DS;
typedef GT::T_Union_of_balls_boundary_3_builder<UBB_DS>     Builder;

typedef K::Point_3                                          Point_3;
typedef K::Sphere_3                                         Sphere_3;
typedef std::vector<Sphere_3>                               Sphere_vector;

typedef GT::T_Union_of_balls_boundary_area_face_3
<UBB_DS, SK, K_output>                                      Get_face_area;


int main(int argc, char *argv[])
{
  CGAL::Timer t;
  std::ifstream in(argv[1]);
  if(!in.is_open())
    return -1;
  Sphere_vector spheres;
  t.start();
  while(!in.eof())
    {
      double x, y, z, r;
      in >> x >> y >> z >> r;
      if(in.eof())
	continue;
      spheres.push_back(Sphere_3(Point_3(x, y, z), r*r));
    }
  in.close();

  UBB_DS HDS(spheres.begin(), spheres.end());
  Builder builder;
  builder(HDS);
  Get_face_area get_face_area(HDS);
  K_output::FT area = 0;
   
  for(UBB_DS::Face_iterator it = HDS.faces_begin(); it != HDS.faces_end(); it++)
   {
     K_output::FT a = get_face_area(it);
     area += a;
   }

  t.stop();
  std::cout << "Mine took " << t.time() << " seconds." << std::endl;
  std::cout << "Surface area: " << area << std::endl;

  return 0;
}
