#include <iostream>
#include <fstream>

#include <CGAL/Simple_cartesian.h>
#include <SBL/IO/VMD_drawer.hpp>

typedef CGAL::Simple_cartesian<double> K;
typedef K::Sphere_3                    Sphere_3;

//Draw a sphere in VMD format
namespace SBL{
  namespace IO{
    template <class Drawer> struct VMD_draw<Drawer, Sphere_3>
    {
      inline VMD_draw(Drawer& drawer, const Sphere_3& S){
	drawer << "graphics top sphere {" << S.center().x() << " " <<  S.center().y() << " " <<  S.center().z()
	       << "} radius " << CGAL::sqrt(S.squared_radius()) + drawer.get_added_radius() << " resolution " << drawer.get_vertex_resolution()
	       << "\n";}
      template <class InputIterator>
      inline VMD_draw(Drawer& drawer, const std::pair<InputIterator, InputIterator>& range){
      	for(InputIterator it = range.first; it != range.second; it++)
      	  VMD_draw(drawer, *it);}
    };
  }
}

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
  SBL::IO::VMD_drawer drawer(out);
  //do not clone an existing molecule
  drawer.set_cloning(false);
  drawer.set_default_color("blue");
  drawer << std::make_pair("Spheres", std::make_pair(spheres.begin(), spheres.end()));
  out.close();
		   
  return 0;
}

