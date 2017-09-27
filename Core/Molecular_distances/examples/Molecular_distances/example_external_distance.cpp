#include <iostream>
#include <fstream>

#include <SBL/CSB/External_distance.hpp>
#include <CGAL/Cartesian_d.h>
#include <SBL/Models/Conformation_traits_point_d.hpp>

typedef CGAL::Cartesian_d<double>                           K;
typedef K::Point_d                                          Conformation;

typedef SBL::CSB::T_External_distance<Conformation, double> Distance;

int main(int argc, char *argv[])
{
  
  Conformation p, q;
  std::ifstream in_p(argv[1]);
  in_p >> p;
  in_p.close();

  std::ifstream in_q(argv[2]);
  in_q >> q;
  in_q.close();
  
  Distance distance;
  std::cout << "External distance : " << distance(p, q) << std::endl;

  return 0;
}
