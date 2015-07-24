#include <iostream>
#include <fstream>

#include <SBL/CSB/Squared_RMSD_internal_distance.hpp>
#include <CGAL/Cartesian_d.h>
#include <CGAL/Cartesian.h>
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

  std::vector<double> coords_p;
  coords_p.push_back(0); coords_p.push_back(0); coords_p.push_back(0);
  coords_p.push_back(1); coords_p.push_back(0); coords_p.push_back(0);
  coords_p.push_back(0); coords_p.push_back(-1);coords_p.push_back(0);
  coords_p.push_back(-1);coords_p.push_back(0); coords_p.push_back(0);
  coords_p.push_back(0); coords_p.push_back(1); coords_p.push_back(0);
  Conformation p(15, coords_p.begin(), coords_p.end());

  std::vector<double> coords_q;
  coords_q.push_back(1);coords_q.push_back(0); coords_q.push_back(0);
  coords_q.push_back(2);coords_q.push_back(0); coords_q.push_back(0);
  coords_q.push_back(1);coords_q.push_back(-1);coords_q.push_back(0);
  coords_q.push_back(0);coords_q.push_back(0); coords_q.push_back(0);
  coords_q.push_back(1);coords_q.push_back(1); coords_q.push_back(0);
  Conformation q(15, coords_q.begin(), coords_q.end());

  RMSD distance;
  std::cout << "RMSD for internal distances: " << CGAL::sqrt(distance(p, q)) << std::endl;

  return 0;
}
