#include <iostream>
#include <fstream>

#include <CGAL/Simple_cartesian.h>
#include <SBL/IO/VMD_drawer.hpp>
#include <SBL/IO/Point_3_molecular_draw.hpp>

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
  SBL::IO::VMD_drawer drawer(out);
  //do not clone an existing molecule
  drawer.set_cloning(false);
  drawer.set_default_color("blue");
  drawer << std::make_pair("Points", std::make_pair(points.begin(), points.end()));
  out.close();
		   
  return 0;
}

