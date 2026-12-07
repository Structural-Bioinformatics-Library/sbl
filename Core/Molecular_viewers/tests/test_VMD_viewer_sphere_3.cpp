#include <iostream>
#include <fstream>

#include <CGAL/Simple_cartesian.h>
#include <SBL/IO/VMD_viewer.hpp>
#include <SBL/IO/Sphere_3_molecular_view.hpp>

typedef CGAL::Simple_cartesian<double> K;
typedef K::Sphere_3                    Sphere_3;

int main(int argc, char *argv[])
{

  if(argc < 2) return -1;
  std::ifstream in(argv[1]);
  std::vector<Sphere_3> spheres;
  while(!in.eof())
    {
      Sphere_3 S;
      in >> S;
      if(!in.eof())
	spheres.push_back(S);
    }
  in.close();

  std::ofstream out("spheres.vmd");
  SBL::IO::VMD_viewer viewer(out);
  //do not clone an existing molecule
  viewer.set_cloning(false);
  viewer.set_color("blue");
  viewer << std::make_pair("Spheres", std::make_pair(spheres.begin(), spheres.end()));
  out.close();
		   
  return 0;
}

