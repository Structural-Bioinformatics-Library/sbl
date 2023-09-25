#include "Morse_functions.hpp"
#include <SBL/GT/ANN_metric_space_proximity_tree.hpp>
#include <SBL/GT/ANN_meta.hpp>
#include <CGAL/Cartesian_d.h>
#include <SBL/GT/Cluster_engine_Morse_theory_based.hpp>
#include <SBL/Modules/Cluster_engine_module.hpp>
#include <SBL/Models/Points_d_file_loader.hpp>

struct Traits
{  
  typedef CGAL::Cartesian_d<double>  K;
  typedef K::Point_d                 Point;
  typedef K::Squared_distance_d      Distance;
  template <class DistanceFunction>
  struct T_NN_query : public SBL::GT::T_ANN_meta<SBL::GT::T_ANN_metric_space_proximity_tree<DistanceFunction> >
  {
    typedef SBL::GT::T_ANN_meta<SBL::GT::T_ANN_metric_space_proximity_tree<DistanceFunction> > Base;
    T_NN_query(DistanceFunction& dist) : Base(dist) {}
  };
  
  typedef SBL::GT::T_Cluster_engine_Morse_theory_based
  <K::Point_d,
   Distance,
   T_NN_query,
 T_Morse_function_for_NNG_density_from_inverse_distance_to_neighbors>
  Cluster_engine;
};

typedef SBL::Modules::T_Cluster_engine_module<Traits>       Cluster_engine_module;
typedef SBL::Models::T_Points_d_file_loader<Traits::Point>  Loader;

int main(int argc, char *argv[])
{
  if (argc < 3) { return -1; }

  Loader loader;
  loader.add_file_name(argv[1]);
  loader.load(true);

  Cluster_engine_module module;
  module.get_points() = &loader.get_data();
  module.get_engine().set_number_of_neighbors(atoi(argv[2]));
  module.run(true, std::cout);
  module.report("example_");
  
  return 0;
}
  
