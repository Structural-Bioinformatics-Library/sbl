#include <CGAL/Cartesian_d.h>
#include "Compare_nearest_neighbors_algorithms.hpp"
#include "Nearest_neighbor_naive.hpp"
#include <ABS-core/CADS/ANN_in_metric_space_LAESA.hpp>

typedef CGAL::Cartesian_d<double> K;
typedef K::Point_d Point;

//Comparison
typedef T_Compare_nearest_neighbors_algorithms<K> Compare;

//Naive Definitions
typedef T_Nearest_neighbor_naive<K> Nearest_neighbor_naive;


//LAESA Definitions
struct Distance
{
  typedef double FT;
  static K::Squared_distance_d s_dist;
  inline FT operator()(const Point& p, const Point& q)const{return CGAL::sqrt(s_dist(p, q));}
};
K::Squared_distance_d  Distance::s_dist;
typedef CADS::T_ANN_in_metric_space_LAESA<Point, Distance> ANN;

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
  compare(naive, ann, Compare::CONSTRUCTION);
  compare(naive, ann, Compare::NEAREST_QUERY);
  compare(naive, ann, Compare::DYNAMICAL);

  return 0;
};
