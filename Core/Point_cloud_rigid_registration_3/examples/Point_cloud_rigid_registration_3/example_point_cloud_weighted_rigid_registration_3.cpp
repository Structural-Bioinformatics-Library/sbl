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

  //This executable requires 2 point clouds and their weights
  //(one weight for each pair of point)
  if(argc < 4) return -1;

  //Read the first point cloud from an input file
  std::vector<Point_3> points_1;
  std::ifstream in1(argv[1]);
  std::string line;
  while(std::getline(in1, line))
    {
      std::stringstream ss(line);
      Point_3 p;
      ss >> p;
      points_1.push_back(p);
    }
  in1.close();

  //Read the second point cloud from an input file
  std::vector<Point_3> points_2;
  std::ifstream in2(argv[2]);
  while(std::getline(in2, line))
    {
      std::stringstream ss(line);
      Point_3 p;
      ss >> p;
      points_2.push_back(p);
    }
  in2.close();

  // Read the weights from an input file
  std::vector<double> weights;
  std::ifstream in3(argv[3]);
  while(std::getline(in3, line))
    {
      std::stringstream ss(line);
      double w;
      ss >> w;
      weights.push_back(w);
    }
  in3.close();

  //prepare the registration
  Point_cloud_rigid_registration_3 registration;
  std::vector<K::FT> points_registered;
  registration.set_weights(weights);

  //make the weighted registration
  registration(points_1, points_2, std::back_inserter(points_registered));

  std::vector<Point_3> centered_1, centered_2;
  Point_3 c1 = CGAL::weighted_centroid(points_1.begin(), points_1.end(), weights);
  Point_3 c2 = CGAL::weighted_centroid(points_2.begin(), points_2.end(), weights);

  for(unsigned i = 0;i < points_1.size(); i++)
    centered_1.push_back(Point_3(points_1[i].x() - c1.x(), points_1[i].y() - c1.y(), points_1[i].z() - c1.z()));

  for(unsigned i = 0;i < points_2.size(); i++)
    centered_2.push_back(Point_3(points_2[i].x() - c2.x(), points_2[i].y() - c2.y(), points_2[i].z() - c2.z()));

  std::cout << "Coords before centering: " << std::endl;
  for(unsigned i = 0; i < points_1.size(); i++)
    std::cout << "\t" << points_1[i].x() << " " << points_1[i].y() << " "  << points_1[i].z() << std::endl;
  std::cout << std::endl << std::endl;
  for(unsigned i = 0; i < points_2.size(); i++)
    std::cout << "\t" << points_2[i].x() << " " << points_2[i].y() << " "  << points_2[i].z() << std::endl;
  std::cout << std::endl << std::endl;

  std::cout << "Coords after centering: " << std::endl;
  for(unsigned i = 0; i < centered_1.size(); i++)
    std::cout << "\t" << centered_1[i].x() << " " << centered_1[i].y() << " "  << centered_1[i].z() << std::endl;
  std::cout << std::endl << std::endl;
  for(unsigned i = 0; i < centered_2.size(); i++)
    std::cout << "\t" << centered_2[i].x() << " " << centered_2[i].y() << " "  << centered_2[i].z() << std::endl;
  std::cout << std::endl << std::endl;

  std::cout << "Transform matrix: " << std::endl;
  registration.print_transform_matrix();

  //Computes the distance between pairs of 3D points
  K::FT d = 0;
  double total_weights = 0;
  for(unsigned i = 0;i < points_1.size(); i++)
    {
      d += weights[i] * (points_1[i] - Point_3(points_registered[3*i], points_registered[3*i + 1], points_registered[3*i + 2])).squared_length();
      total_weights += weights[i];
    }
  d /= total_weights;

  std::cout << "Coords 2 after transform: " << std::endl;
  for(unsigned i = 0; i < points_1.size(); i++)
    std::cout << "\t" << points_registered[3*i] << " " << points_registered[3*i+1] << " "  << points_registered[3*i+2] << std::endl;
  std::cout << std::endl << std::endl;
  
  std::cout << "Rotated and Translated Registration: " << CGAL::sqrt(d) << std::endl;

  return 0;
}
