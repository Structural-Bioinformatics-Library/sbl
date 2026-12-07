// Writes spheres (CGAL::Sphere_3 and CGAL::Weighted_point_3) as a ChimeraX script.
// Usage: test_ChimeraX_viewer_sphere_3.exe [file with CGAL Sphere_3 records]
#include <iostream>
#include <fstream>
#include <vector>

#include <CGAL/Simple_cartesian.h>
#include <SBL/IO/ChimeraX_viewer.hpp>
#include <SBL/IO/Sphere_3_molecular_view.hpp>
#include <SBL/IO/Weighted_point_molecular_view.hpp>

typedef CGAL::Simple_cartesian<double> K;
typedef K::Sphere_3                    Sphere_3;
typedef K::Point_3                     Point_3;
typedef K::Weighted_point_3            Weighted_point_3;

int main(int argc, char *argv[])
{
  std::vector<Sphere_3> spheres;
  if(argc >= 2)
    {
      std::ifstream in(argv[1]);
      Sphere_3 S;
      while(in >> S)
        spheres.push_back(S);
    }
  else
    for(unsigned i = 0; i < 5; i++)
      spheres.push_back(Sphere_3(Point_3(3. * i, 0., 0.), 1.5 * 1.5));

  std::vector<Weighted_point_3> balls;
  for(std::size_t i = 0; i < spheres.size(); i++)
    balls.push_back(Weighted_point_3(spheres[i].center() + K::Vector_3(0., 4., 0.), spheres[i].squared_radius()));

  std::ofstream out("spheres_chimerax.py");
  SBL::IO::ChimeraX_viewer viewer(out);
  viewer.set_graphics_color("blue");
  viewer << std::make_pair("Spheres", std::make_pair(spheres.begin(), spheres.end()));
  viewer.set_graphics_color("orange");
  viewer << std::make_pair("Balls", std::make_pair(balls.begin(), balls.end()));
  viewer.finalize_molecule();
  out.close();

  return spheres.empty() ? 1 : 0;
}
