#include <SBL/CADS/Earth_mover_distance.hpp>
#include <SBL/CADS/Earth_mover_distance_connectivity_constraints_checker.hpp>
#include <SBL/CADS/Earth_mover_distance_vertices_accessor_graph.hpp>
#include <CGAL/Cartesian.h>

typedef CGAL::Cartesian<double>::Point_2                           Point_2;
typedef SBL::CADS::T_Earth_mover_distance_vertices_accessor_graph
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

typedef SBL::CADS::T_Earth_mover_distance<EMD_vertices_accessor, Distance>      EMD;
typedef SBL::CADS::T_Earth_mover_distance_connectivity_constraints_checker<EMD> EMD_cc_checker;

typedef EMD_vertices_accessor::Vertices_container Graph;

int main(int argc, char *argv[])
{
  Graph source;
  boost::add_vertex(EMD_vertices_accessor::Weighted_vertex(Point_2(0, 0), .4), source);
  boost::add_vertex(EMD_vertices_accessor::Weighted_vertex(Point_2(1, 0), .2), source);
  boost::add_vertex(EMD_vertices_accessor::Weighted_vertex(Point_2(2, 0), .4), source);
  Graph demand;
  boost::add_vertex(EMD_vertices_accessor::Weighted_vertex(Point_2(0, 0), .25), demand);
  boost::add_vertex(EMD_vertices_accessor::Weighted_vertex(Point_2(0, 1), .5), demand);
  boost::add_vertex(EMD_vertices_accessor::Weighted_vertex(Point_2(0, 2), .25), demand);

  EMD::set_verbose_mode(1);
  EMD emd;
  EMD::Transportation_plan tplan = emd(source, demand);

  EMD_cc_checker::set_verbose_mode(1);
  EMD_cc_checker checker;
  EMD_cc_checker::result_type res = checker(source, demand, tplan);

  std::cout << tplan << std::endl;
  std::cout << "vertices fraction : " << res.first << std::endl;
  std::cout << "edges fraction : " << res.second << std::endl;

  return 0;
}
