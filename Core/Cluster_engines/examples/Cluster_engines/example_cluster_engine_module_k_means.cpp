#include <CGAL/Cartesian_d.h>
#include <SBL/GT/Cluster_engine_k_means.hpp>
#include <SBL/GT/Cluster_engine_k_means_center_of_mass.hpp>
#include <SBL/Modules/Cluster_engine_module.hpp>
#include <SBL/Models/Points_d_file_loader.hpp>

struct K_means_traits{
  typedef CGAL::Cartesian_d<double>             K;
  typedef K::Point_d                            Point_type;
  typedef K::Vector_d                           Vector_type;
  typedef K::Squared_distance_d                 Cost;
  
  typedef SBL::GT::T_Cluster_engine_k_means_com_euclidean<Point_type, Vector_type> Center_of_mass;
};


struct Traits
{  
  typedef CGAL::Cartesian_d<double>             K;
  typedef K::Point_d                            Point;
  typedef K::Squared_distance_d                 Cost;
  typedef SBL::GT::T_Cluster_engine_k_means<K_means_traits>  Cluster_engine;
};

typedef SBL::Modules::T_Cluster_engine_module<Traits>       Cluster_engine_module;
typedef SBL::Models::T_Points_d_file_loader<Traits::Point>  Loader;

int main(int argc, char *argv[])
{
  Loader loader;
  loader.add_file_name(argv[1]);
  loader.load(true);

  Cluster_engine_module module;
  Traits::Cluster_engine::set_k(atoi(argv[2]));
  module.get_points() = &loader.get_data();
  module.run(true, std::cout);
  module.report("example_");
  
  return 0;
}
  
