#include <SBL/CADS/Earth_mover_distance_with_connectivity_constraints.hpp>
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

typedef SBL::CADS::T_Earth_mover_distance_with_connectivity_constraints<EMD_vertices_accessor, Distance> EMD;

typedef EMD_vertices_accessor::Vertices_container Graph;

int main(int argc, char *argv[])
{
  EMD::set_verbose_mode(1);
  
  Graph source;
  boost::add_vertex(EMD_vertices_accessor::Weighted_vertex(Point_2(0, 0), .4), source);
  boost::add_vertex(EMD_vertices_accessor::Weighted_vertex(Point_2(1, 0), .2), source);
  boost::add_vertex(EMD_vertices_accessor::Weighted_vertex(Point_2(2, 0), .4), source);
  Graph demand;
  boost::add_vertex(EMD_vertices_accessor::Weighted_vertex(Point_2(0, 0), .25), demand);
  boost::add_vertex(EMD_vertices_accessor::Weighted_vertex(Point_2(0, 1), .5), demand);
  boost::add_vertex(EMD_vertices_accessor::Weighted_vertex(Point_2(0, 2), .25), demand);

  std::cout << "Modes: " << EMD::get_algorithm_type() << ", " << EMD::get_edge_selection_strategy() << ", " << EMD::get_recursion_mode() << std::endl;
  EMD emd;
  EMD::Transportation_plan tplan = emd(source, demand);
	  
  tplan.dump(std::cout);

  return 0;
}
