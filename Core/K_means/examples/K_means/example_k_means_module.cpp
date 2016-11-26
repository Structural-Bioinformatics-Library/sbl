#include <CGAL/Cartesian_d.h>
#include <SBL/Models/Points_d_file_loader.hpp>
#include <SBL/Modules/K_means_module.hpp>

struct Traits
{  
  typedef CGAL::Cartesian_d<double> Geometric_kernel;
  typedef Geometric_kernel::Point_d Point;
  struct Distance
  {
    typedef double FT;
    double operator()(const Point& a, const Point& b){return (b-a).squared_length();}
  };
};

typedef SBL::Modules::T_K_means_module<Traits>            K_means_module;
typedef SBL::Models::T_Points_d_file_loader<Traits::Point>Loader;

int main(int argc, char *argv[])
{
  Loader loader;
  loader.add_file_name(argv[1]);
  loader.load(true);

  K_means_module module;
  module.set_k(atoi(argv[2]));
  module.get_points() = &loader.get_data();
  module.run(true, std::cout);
  module.report("example_");
  
  return 0;

}
  
