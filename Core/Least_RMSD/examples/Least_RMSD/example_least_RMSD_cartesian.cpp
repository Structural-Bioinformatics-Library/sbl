#include <iostream>
#include <fstream>

#include "ABS-core/CSB/Least_RMSD_cartesian.hpp"
#include <CGAL/Cartesian_d.h>
#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Interval_nt.h>
//Works with primitive types

typedef CGAL::Cartesian_d<double> K;
typedef K::Point_d              Conformation;
typedef CSB::T_Least_RMSD_cartesian<Conformation> LRMSD;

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

  LRMSD distance;
  std::cout << "LRMSD: " << distance(p, q) << std::endl;

  return 0;
}
