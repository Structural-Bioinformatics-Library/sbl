#include <SBL/CADS/Earth_mover_distance_vertices_accessor_graph.hpp>
#include <SBL/Modules/Earth_mover_distance_module.hpp>
#include <CGAL/Cartesian.h>

typedef CGAL::Cartesian<double>::Point_2                          Point_2;
class Traits
{
public:
  typedef SBL::CADS::T_Earth_mover_distance_vertices_accessor_graph
  <Point_2, double>                                                 EMD_vertices_accessor;
  
  class EMD_distance
  {
  public:
    typedef double FT;
    inline FT operator()(const Point_2& u, const Point_2& v)const
    {
      return CGAL::sqrt(CGAL::squared_distance(u, v));
    }
  };//end class EMD_distance
};//end class Traits

typedef SBL::Modules::T_Earth_mover_distance_module<Traits> EMD_module;

typedef Traits::EMD_vertices_accessor::Vertices_container Graph;

int main(int argc, char *argv[])
{  
  Graph source;
  boost::add_vertex(Traits::EMD_vertices_accessor::Weighted_vertex(Point_2(0, 0), .4), source);
  boost::add_vertex(Traits::EMD_vertices_accessor::Weighted_vertex(Point_2(1, 0), .2), source);
  boost::add_vertex(Traits::EMD_vertices_accessor::Weighted_vertex(Point_2(2, 0), .4), source);
  Graph demand;
  boost::add_vertex(Traits::EMD_vertices_accessor::Weighted_vertex(Point_2(0, 0), .25), demand);
  boost::add_vertex(Traits::EMD_vertices_accessor::Weighted_vertex(Point_2(0, 1), .5), demand);
  boost::add_vertex(Traits::EMD_vertices_accessor::Weighted_vertex(Point_2(0, 2), .25), demand);

  EMD_module module;

  module.get_source() = &source;
  module.get_demand() = &demand;

  module.run(true, std::cout);
  module.statistics(std::cout);
  
  std::string prefix = "emd_module_example_";
  module.report(prefix);

  return 0;
}
