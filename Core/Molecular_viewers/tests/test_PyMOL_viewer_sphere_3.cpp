#include <iostream>
#include <fstream>

//idee: On a le viewer qui est template


//la classe view est templater par le viewer et l'objet a dessiner. 2 choses:

//-- si le dessin n'est pas specifique du viewer, on peut en faire ungeneral

//-- sinon on peut faire du template partial specialization

#include <CGAL/Simple_cartesian.h>
#include <SBL/IO/PyMOL_viewer.hpp>
#include <SBL/IO/Sphere_3_molecular_view.hpp>

typedef CGAL::Simple_cartesian<double> K;
typedef K::Sphere_3                    Sphere_3;

int main(int argc, char *argv[])
{

  std::vector<Sphere_3> spheres;
  if(argc >= 2)
    {
      std::ifstream in(argv[1]);
      while(!in.eof())
        {
          Sphere_3 S;
          in >> S;
          if(!in.eof())
            spheres.push_back(S);
        }
      in.close();
    }
  else // without input file: five spheres along x
    for(unsigned i = 0; i < 5; i++)
      spheres.push_back(Sphere_3(K::Point_3(3. * i, 0., 0.), 1.5 * 1.5));

  std::ofstream out("spheres.py");
  SBL::IO::PyMOL_viewer viewer(out);
  //do not clone an existing molecule
  viewer.set_cloning(false);
  viewer.set_color("blue");
  viewer << std::make_pair("Spheres", std::make_pair(spheres.begin(), spheres.end()));
  // loads the accumulated CGO list as the object "Spheres"
  viewer.finalize_molecule();
  out.close();
		   
  return 0;
}

