#include <iostream>
#include <fstream>

#include <SBL/GT/Spherical_kernel_extension_3.hpp>
#include <CGAL/Algebraic_kernel_for_spheres_2_3.h>
#include <CGAL/Exact_spherical_kernel_3.h>

//Kernel for representing geometric objects on a sphere, and for
//computations on a sphere.
typedef CGAL::Exact_spherical_kernel_3 SK;

//Extension of the Spherical Kernel.
typedef SBL::GT::T_Spherical_kernel_extension_3<SK>   Extension;

int main(int argc, char *argv[])
{

  //Creation of 3 spheres intersecting at two points.
  SK::Sphere_3 S_1(SK::Point_3(0, 0, 0), 1);
  SK::Sphere_3 S_2(SK::Point_3(1, 0, 0), 1);
  SK::Sphere_3 S_3(SK::Point_3(1, -1, 0), 1);

  //Creation of two points on each side of the plane containing the
  //centers of the 3 spheres.
  SK::Point_3  p_ref_1(0, 0, 1);
  SK::Point_3  p_ref_2(0, 0, -1);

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
