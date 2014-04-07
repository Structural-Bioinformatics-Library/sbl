#include <iostream>
#include <fstream>

#include "ABS-core/GT/Spherical_kernel_extension_3.hpp"
#include <CGAL/Cartesian.h>
#include <CGAL/Algebraic_kernel_for_spheres_2_3.h>
#include <CGAL/Spherical_kernel_3.h>

//Base kernel for representing number types and geometric objects.

typedef CGAL::Cartesian<double>                           KB;

//Algebraic operations used for computations on a sphere.
typedef CGAL::Algebraic_kernel_for_spheres_2_3<KB::FT> AK;

//Kernel for representing geometric objects on a sphere, and for
//computations on a sphere.
typedef CGAL::Spherical_kernel_3<KB, AK>               K;

//Extension of the Spherical Kernel.
typedef GT::T_Spherical_kernel_extension_3<K> Extension;

int main(int argc, char *argv[])
{

  //Creation of 3 spheres intersecting at two points.
  K::Sphere_3 S_1(K::Point_3(0, 0, 0), 1);
  K::Sphere_3 S_2(K::Point_3(1, 0, 0), 1);
  K::Sphere_3 S_3(K::Point_3(1, -1, 0), 1);

  //Creation of two points on each side of the plane containing the
  //centers of the 3 spheres.
  K::Point_3  p_ref_1(0, 0, 1);
  K::Point_3  p_ref_2(0, 0, -1);

  //Check that seing an oriented circular arc from a side of the plane
  //containing the centers of the 3 spheres, is equivalent to see its
  //opposite circular arc from the other side of the plane.
  std::cout << "[(S_1, S_2, S_3), p_ref = (0, 0, 1)] vs  [(S_2, S_1, S_3), p_ref = (0, 0, -1)]: " 
	    << Extension::Is_counter_clockwise_oriented()(S_1, S_2, S_3, p_ref_1)
	    << " == "
	    << Extension::Is_counter_clockwise_oriented()(S_2, S_1, S_3, p_ref_2)
	    << std::endl;

  return 0;
}
