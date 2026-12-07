// Writes points, segments, triangles and a text label as a ChimeraX script.
// Usage: test_ChimeraX_viewer_point_3.exe [file with "x y z w" lines]
// Without argument, a small helix of points is used.
#include <iostream>
#include <fstream>
#include <cmath>
#include <string>
#include <vector>

#include <CGAL/Simple_cartesian.h>
#include <SBL/IO/ChimeraX_viewer.hpp>
#include <SBL/IO/Point_3_molecular_view.hpp>
#include <SBL/IO/Text_molecular_view.hpp>

typedef CGAL::Simple_cartesian<double> K;
typedef K::Point_3                     Point_3;

int main(int argc, char *argv[])
{
  std::vector<Point_3> points;
  if(argc >= 2)
    {
      std::ifstream in(argv[1]);
      Point_3 p; double w;
      while(in >> p >> w)
        points.push_back(p);
    }
  else
    for(unsigned i = 0; i < 20; i++)
      points.push_back(Point_3(5. * std::cos(0.6 * i), 5. * std::sin(0.6 * i), 0.5 * i));

  std::vector<std::pair<Point_3, Point_3> > lines;
  std::vector<CGAL::Triple<Point_3, Point_3, Point_3> > triangles;
  for(std::size_t i = 0; i + 1 < points.size(); i++)
    lines.push_back(std::make_pair(points[i], points[i + 1]));
  for(std::size_t i = 0; i + 2 < points.size(); i += 2)
    triangles.push_back(CGAL::make_triple(points[i], points[i + 1], points[i + 2]));

  std::ofstream out("points_chimerax.py");
  SBL::IO::ChimeraX_viewer viewer(out);
  viewer.set_vertex_radius(0.3);
  viewer.set_edge_radius(0.1);
  viewer.set_graphics_color("blue");
  viewer << std::make_pair("Points", std::make_pair(points.begin(), points.end()));
  viewer.finalize_molecule();
  viewer.set_graphics_color("green");
  viewer << std::make_pair("Lines", std::make_pair(lines.begin(), lines.end()));
  viewer.finalize_molecule();
  viewer.set_graphics_color("red");
  viewer.set_transparent(true);
  viewer << std::make_pair("Triangles", std::make_pair(triangles.begin(), triangles.end()));
  viewer << std::make_pair(std::string("first point's label"), points.front());
  viewer.finalize_molecule();
  out.close();

  return points.empty() ? 1 : 0;
}
