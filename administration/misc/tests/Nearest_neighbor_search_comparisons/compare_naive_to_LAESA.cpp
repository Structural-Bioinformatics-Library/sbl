#include <CGAL/Cartesian_d.h>
#include "Compare_nearest_neighbors_algorithms.hpp"
#include "Nearest_neighbor_naive.hpp"
#include <ABS-core/CADS/ANN_in_metric_space_LAESA.hpp>

typedef CGAL::Cartesian_d<double> K;

//Comparison
typedef T_Compare_nearest_neighbors_algorithms<K> Compare;

struct Distance
{
public:
  typedef double     FT;
  typedef K::Point_d Point;
private:
  static K::Squared_distance_d s_dist;
public:
  inline FT operator()(const Point& p, const Point& q)const{return CGAL::sqrt(s_dist(p, q));}
};
K::Squared_distance_d  Distance::s_dist;

typedef T_Nearest_neighbor_naive<Distance>          Nearest_neighbor_naive;
typedef CADS::T_ANN_in_metric_space_LAESA<Distance> ANN;
typedef CADS::T_ANN_in_metric_space_LAESA<Distance, true> ANN_with_prebuild_pivots;

int main( int argc, char **argv )
{
  const unsigned DIMENSION = 207;
  unsigned N = 10000;
  double box_size = 100.;
  unsigned nb_pivots = 10;
  double looseness = 0.;
  if(argc > 1)
    N = atoi(argv[1]);
  if(argc > 2)
    nb_pivots = atoi(argv[2]);
  if(argc > 3)
    looseness = atof(argv[3]);

  Compare compare(DIMENSION, box_size, N);
  Nearest_neighbor_naive naive;
  ANN ann(nb_pivots);
  ann.set_looseness(looseness);

  compare(ann, naive, Compare::CONSTRUCTION);
  compare(ann, naive, Compare::NEAREST_QUERY);
  compare(ann, naive, Compare::DYNAMICAL);

  return 0;
};
