#include <CGAL/Cartesian_d.h>
#include <SBL/Modules/Cluster_engine_module.hpp>
#include <SBL/Models/Points_d_file_loader.hpp>

struct Traits
{  
  typedef CGAL::Cartesian_d<double>             Geometric_kernel;
  typedef Geometric_kernel::Squared_distance_d  Distance;
};
typedef SBL::Modules::T_Cluster_engine_module<Traits>  Cluster_engine_module;
typedef SBL::Models::T_Points_d_file_loader
<Traits::Geometric_kernel::Point_d>               Loader;

int main(int argc, char *argv[])
{
  Loader loader;
  loader.add_file_name(argv[1]);
  loader.load(true);

  Cluster_engine_module module;
  module.set_k(atoi(argv[2]));
  module.get_points() = &loader.get_data();
  module.run(true, std::cout);
  module.report("example_");
  
  return 0;
}
  
