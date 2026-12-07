#include <CGAL/Cartesian_d.h>
#include <SBL/GT/Cluster_engine_k_means.hpp>
#include <SBL/GT/Cluster_engine_k_means_center_of_mass.hpp>
#include <SBL/Models/Points_d_file_loader.hpp>

typedef CGAL::Cartesian_d<double>             K;

struct K_means_traits{
  typedef CGAL::Cartesian_d<double>             K;
  typedef K::Point_d                            Point_type;
  typedef K::Vector_d                           Vector_type;
  typedef K::Squared_distance_d                 Cost;
  
  typedef SBL::GT::T_Cluster_engine_k_means_com_euclidean<Point_type, Vector_type> Center_of_mass;
};


typedef SBL::GT::T_Cluster_engine_k_means<K_means_traits>  K_means;
typedef SBL::Models::T_Points_d_file_loader<K::Point_d> Loader;

int main(int argc, char *argv[])
{
  Loader loader;
  loader.add_file_name(argv[1]);
  loader.load(true);

  K_means km;
  std::vector<std::size_t> clusters;
  km.set_k(4);
  km.set_mode("plusplus");
  km(loader.get_data().begin(), loader.get_data().end(), std::back_inserter(clusters));

  std::ofstream out_clusters("clusters.txt");
  km.dump_clusters(clusters.begin(), clusters.end(), out_clusters);
  out_clusters.close();
  
  std::ofstream out_centers("centers.txt");  
//  std::vector<K_means::Center_of_mass> centers;
  //km.get_centers_of_mass(loader.get_data().begin(), loader.get_data().end(), clusters.begin(), clusters.end(), std::back_inserter(centers));
  km.dump_centers(out_centers);
  out_centers.close();
  
  std::cout << "Score : " << km.get_scores(loader.get_data().begin(), loader.get_data().end()).get_stdev() << std::endl;
  return 0;
}
