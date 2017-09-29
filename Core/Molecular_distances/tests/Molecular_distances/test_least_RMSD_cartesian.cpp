#include <iostream>
#include <fstream>

#include <SBL/CSB/Least_RMSD_cartesian.hpp>
#include <CGAL/Cartesian_d.h>
#include <CGAL/Cartesian.h>
#include <SBL/Models/Conformation_traits_point_d.hpp>
#include <SBL/Models/Conformation_traits_vector.hpp>

//Works with primitive types

typedef CGAL::Cartesian_d<double>                      K;
//typedef K::Point_d                                     Conformation;
typedef std::vector<K::FT>                             Conformation;
typedef SBL::CSB::T_Least_RMSD_cartesian<Conformation> LRMSD;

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

  LRMSD distance;
  std::cout << "LRMSD: " << distance(p, q) << std::endl;

  return 0;
}
