#include <iostream>
#include <fstream>

#include <SBL/CSB/Squared_RMSD_internal_distance.hpp>
#include <CGAL/Cartesian_d.h>
#include <CGAL/Cartesian.h>
#include <SBL/Models/Conformation_traits_point_d.hpp>
//Works with primitive types

typedef CGAL::Cartesian_d<double>                           K;
typedef K::Point_d                                          Conformation;
typedef CGAL::Cartesian<double>::Compute_squared_distance_3 Internal_distance_base;

struct Internal_distance : public Internal_distance_base
{
  typedef double                            FT;
  typedef  CGAL::Cartesian<double>::Point_3 Point;
};

typedef SBL::CSB::T_Squared_RMSD_internal_distance<Conformation, Internal_distance>     RMSD;

int main(int argc, char *argv[])
{
  //Read 3D points from an input file
  if(argc < 3) return -1;
  
  Conformation p, q;
  std::ifstream in_p(argv[1]);
  in_p >> p;
  in_p.close();

  std::ifstream in_q(argv[2]);
  in_q >> q;
  in_q.close();
  
  RMSD distance;
  std::cout << "RMSD for internal distances: " << CGAL::sqrt(distance(p, q)) << std::endl;

  return 0;
}
