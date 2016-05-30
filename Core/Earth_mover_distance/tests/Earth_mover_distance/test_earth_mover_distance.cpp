#include <SBL/CADS/Earth_mover_distance.hpp>
#include <SBL/CADS/Earth_mover_distance_vertices_accessor_vector.hpp>
#include <CGAL/Cartesian.h>

typedef CGAL::Cartesian<double>::Point_2                           Point_2;
typedef SBL::CADS::T_Earth_mover_distance_vertices_accessor_vector
<Point_2, double>                                                  EMD_vertices_accessor;
class Distance
{
public:
  typedef double FT;
  inline FT operator()(const Point_2& u, const Point_2& v)const
  {
    return CGAL::sqrt(CGAL::squared_distance(u, v));
  }
};

typedef SBL::CADS::T_Earth_mover_distance<EMD_vertices_accessor, Distance> EMD;

int main(int argc, char *argv[])
{
  EMD::set_verbose_mode(1);
  
  std::vector<EMD_vertices_accessor::Weighted_vertex> source;
  source.push_back(EMD_vertices_accessor::Weighted_vertex(Point_2(0, 0), .4));
  source.push_back(EMD_vertices_accessor::Weighted_vertex(Point_2(1, 0), .2));
  source.push_back(EMD_vertices_accessor::Weighted_vertex(Point_2(2, 0), .4));
  std::vector<EMD_vertices_accessor::Weighted_vertex> demand;
  demand.push_back(EMD_vertices_accessor::Weighted_vertex(Point_2(0, 0), .25));
  demand.push_back(EMD_vertices_accessor::Weighted_vertex(Point_2(0, 1), .5));
  demand.push_back(EMD_vertices_accessor::Weighted_vertex(Point_2(0, 2), .25));

  EMD emd;
  EMD::Transportation_plan tplan = emd(source, demand);
	  
  std::cout << tplan << std::endl;

  return 0;
}
