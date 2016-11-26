#include <CGAL/Cartesian_d.h>
#include <SBL/GT/Cluster_engine_k_means.hpp>
#include <SBL/Models/Points_d_file_loader.hpp>
typedef CGAL::Cartesian_d<double> K;
typedef K::Squared_distance_d     Distance;
typedef SBL::GT::T_Cluster_engine_k_means_point_selector_minimax<K, Distance>   Selector;
//typedef SBL::GT::T_Cluster_engine_k_means_point_selector_plus_plus<K, Distance> Selector;
//typedef SBL::GT::T_Cluster_engine_k_means_point_selector_random<K, Distance>    Selector;
typedef SBL::GT::T_Cluster_engine_k_means<K, Distance>                          K_means;
typedef SBL::Models::T_Points_d_file_loader<K::Point_d>                         Loader;

int main(int argc, char *argv[])
{
  Loader loader;
  loader.add_file_name(argv[1]);
  loader.load(true);

  Selector select;
  K_means km;
  std::vector<std::size_t> clusters;
  double score = km(4, select, loader.get_data().begin(), loader.get_data().end(), std::back_inserter(clusters));
  std::cout << "Score : " << score << std::endl;

  std::ofstream out_clusters("clusters.txt");
  km.dump_clusters(clusters.begin(), clusters.end(), out_clusters);
  out_clusters.close();
  
  std::ofstream out_centers("centers.txt");  
  std::vector<K_means::Center_of_mass> centers;
  km.get_centers_of_mass(loader.get_data().begin(), loader.get_data().end(), clusters.begin(), clusters.end(), std::back_inserter(centers));
  km.dump_centers(centers.begin(), centers.end(), out_centers);
  out_centers.close();
  
  return 0;
}
