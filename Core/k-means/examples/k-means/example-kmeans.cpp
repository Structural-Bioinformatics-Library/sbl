

#include <CGAL/Simple_cartesian.h>
#include <SBL/GT/K_means_clustering_algorithm.h>

typedef CGAL::Simple_cartesian<double> K;
typedef K::Point_2 Point_2;
typedef K::Vector_2 Vector_2;

//K::Compute_squared_distance_2 squared_distance_2;
typedef T_k_means_clustering_algorithm<Point_2, Vector_2, K::Compute_squared_distance_2> K_means;





#include <SBL/Models/Points_d_file_loader.hpp>
#include <CGAL/Cartesian_d.h>

typedef CGAL::Cartesian_d<double>::Point_d Point_d;
typedef SBL::Models::T_Points_d_file_loader<Point_d>  Loader;

int main(int argc, char *argv[])
{
Loader loader;
loader.add_file_name(argv[1]);
loader.load(true);

  std::vector<Point_2> data;
  std::size_t s = 10;
  std::size_t num_iters = 5;
  
  K_means(data, s,   SBL_KM_RANDOM_INITIALIZATION, num_iters);

  return 1;

}
  
