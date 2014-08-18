//! \addExecutableToApplications{sbl-modeclust-euclid-2d.exe, Persistence based clustering on a given set of molecular conformations using euclidean distance, Conformational_clustering}

#include "Conformational_clustering_manager.hpp"
#include "Conformational_clustering_density_functions.hpp"

#include<CGAL/Cartesian.h>

typedef CGAL::Cartesian<double>                            K;
typedef K::FT                                              FT;
struct Sample : public K::Point_2
{
  double height;
  Sample(): K::Point_2(), height() {}
  Sample(double x, double y, double h): K::Point_2(x, y), height(h) {}
  friend std::ostream& operator<<(std::ostream& out, const Sample& s)
  {
    out << s.x() << " " << s.y() << " " << s.height;
    return out;
  }
};

namespace boost { namespace serialization {

    template <class Archive>
    void serialize(Archive& ar, Sample& sample, boost::serialization::version_type flags)
    {
      double x = sample.x();
      double y = sample.y();
      double h = sample.height;
      ar & boost::serialization::make_nvp("x", x);
      ar & boost::serialization::make_nvp("y", y);
      ar & boost::serialization::make_nvp("height", h);
      sample = Sample(x, y, h);
    }
  }}

struct Distance_base
{
  typedef K::FT                 FT;
  typedef Sample                Point;
  FT operator()(const Sample& p, const Sample& q)const
  {
    return CGAL::sqrt(CGAL::squared_distance(p, q));
  }
};

struct  Elevating_function
{
  typedef double FT;
  template <class Graph>
  FT operator()(typename boost::graph_traits<Graph>::vertex_descriptor u, Graph& G)const
  {
    return G[u].height;
  }
  template <class Graph>
  FT operator()(typename boost::graph_traits<Graph>::edge_descriptor e, Graph& G)const
  {
    return G[boost::target(e, G)].height - G[boost::source(e, G)].height;
  }
};
  
typedef T_Conformational_clustering_traits<Sample, Distance_base, Elevating_function> Traits;
typedef T_Conformational_clustering_manager<Traits>                                   Manager;

int main(int argc, char *argv[])
{
  Manager manager("sbl-modeclust-euclid-2d", 
		  "Input data are 2d points in Euclidean space with a height.\nThe modes are those of a density estimate derived from a nearest neighbor graph\ndefined over the points.");
 
  manager.parse_command_line(argc, argv);
  manager.run_application();

  return 0;
}
