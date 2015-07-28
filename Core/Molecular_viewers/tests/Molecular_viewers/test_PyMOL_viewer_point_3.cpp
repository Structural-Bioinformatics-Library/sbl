#include <iostream>
#include <fstream>

//idee: On a le viewer qui est template


//la classe view est templater par le viewer et l'objet a dessiner. 2 choses:

//-- si le dessin n'est pas specifique du viewer, on peut en faire ungeneral

//-- sinon on peut faire du template partial specialization

#include <CGAL/Simple_cartesian.h>
#include <SBL/IO/PyMOL_viewer.hpp>
#include <SBL/IO/Point_3_molecular_view.hpp>

typedef CGAL::Simple_cartesian<double> K;
typedef K::Point_3                     Point_3;

int main(int argc, char *argv[])
{

  if(argc < 2) return -1;
  std::ifstream in(argv[1]);
  std::vector<Point_3> points;
  std::vector<std::pair<Point_3, Point_3> > lines;
  std::vector<CGAL::Triple<Point_3, Point_3, Point_3> > triangles;
  while(!in.eof())
    {
      Point_3 p; double w;
      in >> p >> w;
      if(!in.eof())
	{
	  points.push_back(p);
	  if(points.size() > 2)
	    lines.push_back(std::make_pair(points.front(), points.back()));
	  if(lines.size() > 2)
	    triangles.push_back(CGAL::make_triple(lines.front().first, lines.front().second, lines.back().second));
	}
    }
  in.close();

  std::ofstream out("points.py");
  SBL::IO::PyMOL_viewer viewer(out);
  //do not clone an existing molecule
  viewer.set_cloning(false);
  viewer.set_color("blue");
  viewer << std::make_pair("Points", std::make_pair(points.begin(), points.end()));
  viewer.set_color("green");
  viewer << std::make_pair("Lines", std::make_pair(lines.begin(), lines.end()));
  viewer.set_color("red");
  viewer << std::make_pair("Triangles", std::make_pair(triangles.begin(), triangles.end()));
  out.close();
		   
  return 0;
}

