#include <iostream>
#include <fstream>

#include <SBL/CSB/Least_RMSD_cartesian.hpp>
#include <CGAL/Cartesian_d.h>
#include <CGAL/Cartesian.h>
//Works with primitive types

typedef CGAL::Cartesian_d<double>                      K;
typedef K::Point_d                                     Conformation;
typedef SBL::CSB::T_Least_RMSD_cartesian<Conformation> LRMSD;

int main(int argc, char *argv[])
{

  //Read 3D points from an input file
  if(argc < 3) return -1;

  std::vector<double> coords_p;
  std::ifstream in_p(argv[1]);
  while(!in_p.eof())
    {
      K::FT d; in_p >> d;
      coords_p.push_back(d);
    }
  in_p.close();
  // coords_p.push_back(0); coords_p.push_back(0); coords_p.push_back(1);
  // coords_p.push_back(1); coords_p.push_back(0); coords_p.push_back(0);
  // coords_p.push_back(0); coords_p.push_back(-1);coords_p.push_back(0);
  // coords_p.push_back(-1);coords_p.push_back(0); coords_p.push_back(0);
  // coords_p.push_back(0); coords_p.push_back(1); coords_p.push_back(0);


  std::vector<double> coords_q;
  std::ifstream in_q(argv[1]);
  while(!in_q.eof())
    {
      K::FT d; in_q >> d;
      coords_q.push_back(d);
    }
  in_q.close();
  // coords_q.push_back(1);coords_q.push_back(0); coords_q.push_back(0);
  // coords_q.push_back(2);coords_q.push_back(0); coords_q.push_back(0);
  // coords_q.push_back(1);coords_q.push_back(-1);coords_q.push_back(0);
  // coords_q.push_back(0);coords_q.push_back(0); coords_q.push_back(0);
  // coords_q.push_back(1);coords_q.push_back(1); coords_q.push_back(2);

  Conformation q(coords_p.size(), coords_p.begin(), coords_p.end());
  Conformation p(coords_q.size(), coords_p.begin(), coords_p.end());

  LRMSD distance;
  std::cout << "LRMSD: " << distance(p, q) << std::endl;

  return 0;
}
