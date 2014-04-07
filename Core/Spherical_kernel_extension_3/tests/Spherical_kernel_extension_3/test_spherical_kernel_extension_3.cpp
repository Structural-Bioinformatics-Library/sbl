#include <iostream>
#include <fstream>

#include "ABS-core/GT/Spherical_kernel_extension_3.hpp"

#include <CGAL/Cartesian.h>
#include <CGAL/Algebraic_kernel_for_spheres_2_3.h>
#include <CGAL/Spherical_kernel_3.h>
typedef CGAL::Cartesian<double>                        KB;
typedef CGAL::Algebraic_kernel_for_spheres_2_3<KB::FT> AK;
typedef CGAL::Spherical_kernel_3<KB, AK>               K;

// #include <CGAL/Exact_spherical_kernel_3.h>
// typedef CGAL::Exact_spherical_kernel_3  K;

typedef GT::T_Spherical_kernel_extension_3<K> Extension;

int main(int argc, char *argv[])
{
  K::Sphere_3 S_1(K::Point_3(0, 0, 0), 1);
  K::Sphere_3 S_2(K::Point_3(1, 0, 0), 1);
  K::Sphere_3 S_3(K::Point_3(1, -1, 0), 1);
  K::Point_3  p_ref_1(0, 0, 1);
  K::Point_3  p_ref_2(0, 0, -1);

  std::cout << "S_1 = " << S_1 << std::endl;
  std::cout << "S_2 = " << S_2 << std::endl;
  std::cout << "S_3 = " << S_3 << std::endl;

  std::cout << "Check that opposite circular arcs have the same orientation when looked with opposite spheres:" << std::endl;

  std::cout << "[(S_1, S_2, S_3), p_ref = (0, 0, 1)] vs  [(S_2, S_1, S_3), p_ref = (0, 0, -1)]: " 
	    << Extension::Is_counter_clockwise_oriented()(S_1, S_2, S_3, p_ref_1)
	    << " == "
	    << Extension::Is_counter_clockwise_oriented()(S_2, S_1, S_3, p_ref_2)
	    << std::endl;

  std::cout << "[(S_1, S_2, S_3), p_ref = (0, 0, -1)] vs  [(S_2, S_1, S_3), p_ref = (0, 0, 1)]: " 
	    << Extension::Is_counter_clockwise_oriented()(S_1, S_2, S_3, p_ref_2)
	    << " == "
	    << Extension::Is_counter_clockwise_oriented()(S_2, S_1, S_3, p_ref_1)
	    << std::endl;

  std::cout << "[(S_3, S_1, S_2), p_ref = (0, 0, 1)] vs  [(S_1, S_3, S_2), p_ref = (0, 0, -1)]: " 
	    << Extension::Is_counter_clockwise_oriented()(S_3, S_1, S_2, p_ref_1)
	    << " == "
	    << Extension::Is_counter_clockwise_oriented()(S_1, S_3, S_2, p_ref_2)
	    << std::endl;

  std::cout << "[(S_3, S_1, S_2), p_ref = (0, 0, -1)] vs  [(S_1, S_3, S_2), p_ref = (0, 0, 1)]: " 
	    << Extension::Is_counter_clockwise_oriented()(S_3, S_1, S_2, p_ref_2)
	    << " == "
	    << Extension::Is_counter_clockwise_oriented()(S_1, S_3, S_2, p_ref_1)
	    << std::endl;

  std::cout << "[(S_2, S_3, S_1), p_ref = (0, 0, 1)] vs  [(S_3, S_2, S_1), p_ref = (0, 0, -1)]: " 
	    << Extension::Is_counter_clockwise_oriented()(S_2, S_3, S_1, p_ref_1)
	    << " == "
	    << Extension::Is_counter_clockwise_oriented()(S_3, S_2, S_1, p_ref_2)
	    << std::endl;

  std::cout << "[(S_2, S_3, S_1), p_ref = (0, 0, -1)] vs  [(S_3, S_2, S_1), p_ref = (0, 0, 1)]: " 
	    << Extension::Is_counter_clockwise_oriented()(S_2, S_3, S_1, p_ref_2)
	    << " == "
	    << Extension::Is_counter_clockwise_oriented()(S_3, S_2, S_1, p_ref_1)
	    << std::endl;


  return 0;
}
