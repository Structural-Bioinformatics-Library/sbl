

#include <CGAL/Cartesian_d.h>
#include <SBL/GT/K_means_clustering_algorithm.h>

typedef CGAL::Cartesian_d<double> Kernel_d;
typedef Kernel_d::Point_d Point_d;
typedef Kernel_d::Vector_d Vector_d;


//K::Compute_squared_distance_2 squared_distance_2;
class Distance_d{
public:
  double operator()(const Point_d& a, const Point_d& b){
    return (b-a).squared_length();}
};


typedef T_k_means_clustering_algorithm<Kernel_d,Distance_d> K_means;



#include <SBL/Models/Points_d_file_loader.hpp>
#include <CGAL/Cartesian_d.h>

typedef CGAL::Cartesian_d<double>::Point_d Point_d;
typedef SBL::Models::T_Points_d_file_loader<Point_d>  Loader;


// One test:
// ./example-kmeans.exe data/points-N200-d50.txt
//  210  19:58   ./data.py -f data/points-N200-d50.txt -c clusters.txt

int main(int argc, char *argv[])
{
Loader loader;
loader.add_file_name(argv[1]);
loader.load(true);

  std::vector<Point_d>& data =  loader.get_geometric_model_ensemble();

  std::size_t s = 4;
  std::size_t num_iters = 5;
  
  K_means km(data, s,   SBL_KM_RANDOM_INITIALIZATION, num_iters);
  
  km.dump_clusters("clusters.txt");
  km.dump_centers("centers.txt");
  
  return 1;

}
  
