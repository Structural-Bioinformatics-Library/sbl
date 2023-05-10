#include <CGAL/Cartesian_d.h>
#include "Morse_functions.hpp"
#include <SBL/GT/ANN_metric_space_proximity_tree.hpp>
#include <SBL/GT/ANN_meta.hpp>
#include <SBL/GT/Cluster_engine_Morse_theory_based.hpp>
#include <SBL/Models/Points_d_file_loader.hpp>

typedef CGAL::Cartesian_d<double>  K;
typedef K::Squared_distance_d      Distance;
template <class DistanceFunction>
class T_NN_query : public SBL::GT::T_ANN_meta<SBL::GT::T_ANN_metric_space_proximity_tree<DistanceFunction> >
{
public:
  typedef SBL::GT::T_ANN_meta<SBL::GT::T_ANN_metric_space_proximity_tree<DistanceFunction> > Base;
  T_NN_query(DistanceFunction& dist) : Base(dist) {}
};

typedef SBL::GT::T_Cluster_engine_Morse_theory_based
<K::Point_d,
 Distance,
 T_NN_query,
 T_Morse_function_for_NNG_density_from_inverse_distance_to_neighbors>
                                                                      Cluster_engine;
typedef SBL::Models::T_Points_d_file_loader<K::Point_d>               Loader;

int main(int argc, char *argv[])
{
  if(argc < 3) {return -1;}

  Loader loader;
  loader.add_file_name(argv[1]);
  loader.load(true);

  Cluster_engine engine;
  engine.set_number_of_neighbors(atoi(argv[2]));

  std::vector<std::size_t> clusters;
  engine(loader.get_data().begin(), loader.get_data().end(), std::back_inserter(clusters));
  
  std::ofstream out_clusters("clusters.txt");
  engine.dump_clusters(clusters.begin(), clusters.end(), out_clusters);
  out_clusters.close();
  
  return 0;
}
