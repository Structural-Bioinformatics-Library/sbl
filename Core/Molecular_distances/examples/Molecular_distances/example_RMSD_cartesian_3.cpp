#include <iostream>
#include <fstream>

#include <SBL/GT/RMSD_cartesian_3.hpp>
#include <CGAL/Cartesian.h>

//Works with primitive types

typedef CGAL::Cartesian<double>                        K;
typedef SBL::GT::T_Squared_RMSD_cartesian_3<K>         SRMSD;
typedef SBL::GT::T_RMSD_cartesian_3<K>                 RMSD;
typedef SBL::GT::T_Squared_Least_RMSD_cartesian_3<K>   SLRMSD;
typedef SBL::GT::T_Least_RMSD_cartesian_3<K>           LRMSD;
typedef K::Point_3                                     Point;

int main(int argc, char *argv[])
{

  //Read 3D points from an input file
  if(argc < 3) return -1;
  
  std::list<Point> points1, points2;
  std::ifstream in1(argv[1]);
  while(!in1.eof()){
    Point p;
    in1 >> p;
    points1.push_back(p);
  }
  in1.close();
  
  std::ifstream in2(argv[2]);
  while(!in2.eof()){
    Point p;
    in2 >> p;
    points2.push_back(p);
  }
  in2.close();

  std::cout << "Squared RMSD : " << SRMSD()(points1, points2) << std::endl;
  std::cout << "RMSD         : " << RMSD()(points1, points2) << std::endl;
  std::cout << "Squared LRMSD: " << SLRMSD()(points1, points2) << std::endl;
  std::cout << "LRMSD        : " << LRMSD()(points1, points2) << std::endl;

  return 0;
}
