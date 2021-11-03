#include <iostream>
#include <fstream>
#include <random>

#include <SBL/GT/Point_cloud_rigid_registration_3.hpp>
#include <CGAL/Cartesian.h>
#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Interval_nt.h>
//Works with primitive types

//typedef CGAL::Cartesian<double> K;
//typedef CGAL::Cartesian<CGAL::Interval_nt<false> > K;
typedef CGAL::Cartesian<CGAL::Gmpq> K;
//typedef CGAL::Exact_predicates_inexact_constructions_kernel K;
//typedef CGAL::Exact_predicates_exact_constructions_kernel K;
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

  registration(points, points, std::back_inserter(points_registered));
  K::FT d = 0;
  for(unsigned i = 0;i < points.size(); i++)
    d += (points[i] - Point_3(points_registered[3*i], points_registered[3*i + 1], points_registered[3*i + 2])).squared_length()/(K::FT)points.size();
  std::cout << "Self Registration: " << d << std::endl;

  std::vector<Point_3> points_translated;
  for(unsigned i = 0; i < points.size(); i++)
    points_translated.push_back(Point_3(points[i].x() + 1, points[i].y(), points[i].z()));

  points_registered.clear();
  registration(points, points_translated, std::back_inserter(points_registered));
  d = 0;
  for(unsigned i = 0;i < points.size(); i++)
    d += (points[i] - Point_3(points_registered[3*i], points_registered[3*i + 1], points_registered[3*i + 2])).squared_length()/(K::FT)points.size();
  std::cout << "Translated Registration: " << d << std::endl;

  std::vector<Point_3> points_rotated;
  for(unsigned i = 0; i < points.size(); i++)
    {
      K::FT x = std::cos(CGAL_PI/4)*points[i].x() - std::sin(CGAL_PI/4)*points[i].y();
      K::FT y = std::sin(CGAL_PI/4)*points[i].x() + std::cos(CGAL_PI/4)*points[i].y();
      points_rotated.push_back(Point_3(x, y, points[i].z()));
    }

  points_registered.clear();
  registration(points, points_rotated, std::back_inserter(points_registered));
  d = 0;
  for(unsigned i = 0;i < points.size(); i++)
    d += (points[i] - Point_3(points_registered[3*i], points_registered[3*i + 1], points_registered[3*i + 2])).squared_length()/(K::FT)points.size();
  std::cout << "Rotated Registration: " << d << std::endl;

  std::vector<Point_3> points_transformed;
  for(unsigned i = 0; i < points_rotated.size(); i++)
    points_transformed.push_back(Point_3(points_rotated[i].x() + 1, points_rotated[i].y(), points_rotated[i].z()));

  points_registered.clear();
  registration(points, points_transformed, std::back_inserter(points_registered));
  d = 0;
  for(unsigned i = 0;i < points.size(); i++)
    d += (points[i] - Point_3(points_registered[3*i], points_registered[3*i + 1], points_registered[3*i + 2])).squared_length()/(K::FT)points.size();
  std::cout << "Rotated and Translated Registration: " << d << std::endl;

  std::vector<Point_3> points_unordered(points.begin(), points.end());
  std::shuffle(points_unordered.begin(), points_unordered.end(), std::mt19937(std::random_device()()));

  points_registered.clear();
  registration(points, points_unordered, std::back_inserter(points_registered));
  d = 0;
  for(unsigned i = 0;i < points.size(); i++)
    d += (points[i] - Point_3(points_registered[3*i], points_registered[3*i + 1], points_registered[3*i + 2])).squared_length()/(K::FT)points.size();
  std::cout << "Unordered Registration: " << d << std::endl;

  return 0;
}
