#include <CGAL/Cartesian_d.h>
#include <SBL/GT/K_means.hpp>
#include <SBL/Models/Points_d_file_loader.hpp>

typedef CGAL::Cartesian_d<double> K;
typedef K::Point_d                Point;
typedef K::Vector_d               Vector;

//K::Compute_squared_distance_2 squared_distance_2;
class Distance
{
public:
  typedef double FT;
  double operator()(const Point& a, const Point& b){
    return (b-a).squared_length();}
};

//typedef SBL::GT::T_K_means_point_selector_random<K> Selector;
//typedef SBL::GT::T_K_means_point_selector_plus_plus<K, Distance> Selector;
typedef SBL::GT::T_K_means_point_selector_minimax<K, Distance> Selector;
typedef SBL::GT::T_K_means<K, Distance>            K_means;

typedef SBL::Models::T_Points_d_file_loader<Point>  Loader;

// One test:
// ./example-kmeans.exe data/points-N200-d50.txt
//  210  19:58   ./data.py -f data/points-N200-d50.txt -c clusters.txt

int main(int argc, char *argv[])
{
  Loader loader;
  loader.add_file_name(argv[1]);
  loader.load(true);

  std::vector<Point>& data =  loader.get_data();
  std::size_t s = 4;
  std::size_t num_iters = 5;
  //Selector select(0);//without random
  Selector select;
  K_means km;
  km.set_maximal_number_of_iterations(num_iters);

  std::vector<std::size_t> clusters;
  double score = km(s, select, data.begin(), data.end(), std::back_inserter(clusters));//SBL_KM_RANDOM_INITIALIZATION

  std::cout << "Score : " << score << std::endl;
  std::vector<K_means::Center_of_mass> centers;
  km.get_centers_of_mass(data.begin(), data.end(), clusters.begin(), clusters.end(), std::back_inserter(centers));

  std::ofstream out_clusters("clusters.txt");
  km.dump_clusters(clusters.begin(), clusters.end(), out_clusters);
  out_clusters.close();
  
  std::ofstream out_centers("centers.txt");
  km.dump_centers(centers.begin(), centers.end(), out_centers);
  out_centers.close();
  
  return 1;

}
  
