#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>

#ifndef CGAL_VERSION_GEQ_4_10
#ifndef _CGAL_REGULAR_TRIANGULATION_EUCLIDEAN_TRAITS_3_H_
#define _CGAL_REGULAR_TRIANGULATION_EUCLIDEAN_TRAITS_3_H_
#include <CGAL/Regular_triangulation_euclidean_traits_3.h>
#endif
#else
#ifndef _CGAL_REGULAR_TRIANGULATION_VERTEX_BASE_3_H_
#define _CGAL_REGULAR_TRIANGULATION_VERTEX_BASE_3_H_
#include <CGAL/Regular_triangulation_vertex_base_3.h>
#endif
#endif

#include <CGAL/Regular_triangulation_3.h>
#include <CGAL/Fixed_alpha_shape_vertex_base_3.h>
#include <CGAL/Fixed_alpha_shape_cell_base_3.h>
#include <CGAL/Fixed_alpha_shape_3.h>

#include <CGAL/Exact_spherical_kernel_3.h>
#include <SBL/GT/Union_of_balls_surface_volume_3.hpp>

#include <iostream>
#include <fstream>

//CGAL does not how to convert an interval into a rational.
namespace CGAL { 
  template <bool B>
  class NT_converter<CGAL::Interval_nt<B>, CGAL::Gmpq> : public std::unary_function< CGAL::Interval_nt<B>, CGAL::Gmpq> {
  public:
    CGAL::Gmpq operator()(const CGAL::Interval_nt<B>& x) const {
      return CGAL::Gmpq(CGAL::to_double(x));
    }
  };
}

typedef CGAL::Exact_predicates_inexact_constructions_kernel      K;

// https://doc.cgal.org/latest/Alpha_shapes_3/Alpha_shapes_3_2ex_fixed_weighted_alpha_shapes_3_8cpp-example.html#_a6
#ifdef CGAL_VERSION_GEQ_4_10
typedef CGAL::Regular_triangulation_vertex_base_3<K>      Vbb;
typedef CGAL::Fixed_alpha_shape_vertex_base_3<K,Vbb>      Vb;
typedef CGAL::Regular_triangulation_cell_base_3<K>        Rcb;
typedef CGAL::Fixed_alpha_shape_cell_base_3<K,Rcb>        Cb;
typedef CGAL::Triangulation_data_structure_3<Vb,Cb>       Tds;
typedef CGAL::Regular_triangulation_3<K,Tds>              Triangulation_3;
typedef CGAL::Fixed_alpha_shape_3<Triangulation_3>        Alpha_complex;
#else
// Deprecated: typedef CGAL::Regular_triangulation_euclidean_traits_3<K>        Traits;
typedef K                                                        Traits;
typedef CGAL::Fixed_alpha_shape_vertex_base_3<Traits>            Vb;
typedef CGAL::Fixed_alpha_shape_cell_base_3<Traits>              Cb;
typedef CGAL::Triangulation_data_structure_3<Vb, Cb>             Tds;
typedef CGAL::Regular_triangulation_3<Traits, Tds>               Rt;
typedef CGAL::Fixed_alpha_shape_3<Rt>                            Alpha_complex;
#endif

typedef CGAL::Interval_nt<false>                             FT;
//typedef double                                               FT;
typedef CGAL::Simple_cartesian<FT>                                  KE;
typedef CGAL::Algebraic_kernel_for_spheres_2_3<FT>           AK;
typedef CGAL::Spherical_kernel_3<KE, AK>                     SK;

typedef SBL::GT::T_Union_of_balls_surface_volume_3<Alpha_complex, SK>    Union_of_balls_surface_volume_3;

int main(int argc, char *argv[])
{

  if(argc < 2) return -1;
  std::ifstream in(argv[1]);
  K::FT eps = -1;
  if(argc > 2)
    eps = K::FT(atof(argv[2]));
  std::vector<K::Sphere_3> spheres;
  while(!in.eof())
    {
      K::Point_3 p;
      K::FT r;
      in >> p >> r;

      if(!in.eof())
	spheres.push_back(K::Sphere_3(p, r*r));
    }
  in.close();

  Union_of_balls_surface_volume_3 surface_volume(spheres.begin(), spheres.end());
  std::cout << "Total volume:" << surface_volume.volume() << std::endl;
  std::cout << "Total area:" << surface_volume.area() << std::endl;
  return 0;
}


