#include <iostream>
#include <fstream>
#include <random>

#include <SBL/GT/Point_cloud_rigid_registration_3.hpp>
#include <CGAL/Cartesian.h>

typedef CGAL::Cartesian<double> K;
typedef K::Point_3              Point_3;
typedef SBL::GT::T_Point_cloud_rigid_registration_3<> Point_cloud_rigid_registration_3;

int main(int argc, char *argv[])
{

  //Read 3D points from an input file
  if(argc < 2) return -1;

  std::vector<Point_3> points;
  std::ifstream in(argv[1]);
  while(!in.eof())
    {
      Point_3 p; in >> p;
      points.push_back(p);
    }
  in.close();

  Point_cloud_rigid_registration_3 registration;
  std::vector<K::FT> points_registered;
  std::vector<Point_3> points_transformed;

  std::mt19937 gen(1); //Standard mersenne_twister_engine seeded with rd()
  std::uniform_real_distribution<> dis(0.0, 1.0);

  //Rotates and translates the input points
  for(unsigned i = 0; i < points.size(); i++)
    {
      K::FT x = std::cos(CGAL_PI/4)*points[i].x() - std::sin(CGAL_PI/4)*points[i].y();
      K::FT y = std::sin(CGAL_PI/4)*points[i].x() + std::cos(CGAL_PI/4)*points[i].y();
      K::FT noize = dis(gen); 
      points_transformed.push_back(Point_3(x+20, y+noize, points[i].z()));
    }

  //Makes the registration
  registration(points, points_transformed, std::back_inserter(points_registered));

  //Comptes the distance between pairs of 3D points
  K::FT d = 0;
  for(unsigned i = 0;i < points.size(); i++)
    d += (points[i] - Point_3(points_registered[3*i], points_registered[3*i + 1], points_registered[3*i + 2])).squared_length()/(K::FT)points.size();
  
  std::cout << "Rotated and Translated Registration: " << d << std::endl;

  return 0;
}
