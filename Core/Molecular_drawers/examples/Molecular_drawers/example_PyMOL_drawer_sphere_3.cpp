#include <iostream>
#include <fstream>

//idee: On a le drawer qui est template


//la classe draw est templater par le drawer et l'objet a dessiner. 2 choses:

//-- si le dessin n'est pas specifique du drawer, on peut en faire ungeneral

//-- sinon on peut faire du template partial specialization

#include <CGAL/Simple_cartesian.h>
#include <SBL/IO/PyMOL_drawer.hpp>
#include <SBL/IO/Sphere_3_molecular_draw.hpp>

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

  std::ofstream out("spheres.py");
  SBL::IO::PyMOL_drawer drawer(out);
  //do not clone an existing molecule
  drawer.set_cloning(false);
  drawer.set_default_color("blue");
  drawer << std::make_pair("Spheres", std::make_pair(spheres.begin(), spheres.end()));
  out.close();
		   
  return 0;
}

