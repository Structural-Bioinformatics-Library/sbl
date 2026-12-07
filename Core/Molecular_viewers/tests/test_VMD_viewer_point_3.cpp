#include <iostream>
#include <fstream>

#include <CGAL/Simple_cartesian.h>
#include <SBL/IO/VMD_viewer.hpp>
#include <SBL/IO/Point_3_molecular_view.hpp>

typedef CGAL::Simple_cartesian<double> K;
typedef K::Point_3                     Point_3;

int main(int argc, char *argv[])
{

  if(argc < 2) return -1;
  std::ifstream in(argv[1]);
  std::vector<Point_3> points;
  while(!in.eof())
    {
      Point_3 p; double w;
      in >> p >> w;
      if(!in.eof())
	points.push_back(p);
    }
  in.close();

  std::ofstream out("points.vmd");
  SBL::IO::VMD_viewer viewer(out);
  //do not clone an existing molecule
  viewer.set_cloning(false);
  viewer.set_color("blue");
  viewer << std::make_pair("Points", std::make_pair(points.begin(), points.end()));
  out.close();
		   
  return 0;
}

