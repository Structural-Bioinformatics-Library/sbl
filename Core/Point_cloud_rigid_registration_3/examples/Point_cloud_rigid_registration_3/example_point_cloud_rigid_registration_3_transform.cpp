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
  if(argc < 4) return -1;

  std::vector<Point_3> points1;
  std::vector<Point_3> points2;
  std::vector<Point_3> points3;
  std::ifstream in1(argv[1]);
  while(!in1.eof())
    {
      Point_3 p; in1 >> p;
      points1.push_back(p);
    }
  in1.close();
  std::ifstream in2(argv[2]);
  while(!in2.eof())
    {
      Point_3 p; in2 >> p;
      points2.push_back(p);
    }
  in2.close();
  std::ifstream in3(argv[3]);
  while(!in3.eof())
    {
      Point_3 p; in3 >> p;
      points3.push_back(p);
    }
  in3.close();

  Point_cloud_rigid_registration_3 registration(points1, points2);
  std::vector<double> points_transformed;

  registration.transform(points3, std::back_inserter(points_transformed));

  //Print the transformed points
  K::FT d = 0;
  for(unsigned i = 0;i < points1.size(); i++)
    {
      std::cout << points_transformed[3*i] << " " << points_transformed[3*i+1] << " " << points_transformed[3*i+2] << std::endl;
      d +=
	(points1[i].x() - points_transformed[3*i])*(points1[i].x() - points_transformed[3*i]) +
	(points1[i].y() - points_transformed[3*i+1])*(points1[i].y() - points_transformed[3*i+1]) +
	(points1[i].z() - points_transformed[3*i+2])*(points1[i].z() - points_transformed[3*i+2]);	
    }

  std::cout << "Distance from first set of points and the transformed third set of points : " << d << std::endl;
  std::cout << "Reference centroid : " << registration.get_reference_centroid() << std::endl;

  

  return 0;
}
