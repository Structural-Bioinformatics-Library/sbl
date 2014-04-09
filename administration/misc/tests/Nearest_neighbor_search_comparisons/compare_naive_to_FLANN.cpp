#include <CGAL/Cartesian_d.h>
#include "Compare_nearest_neighbors_algorithms.hpp"
#include "Nearest_neighbor_naive.hpp"
#include "ANN_FLANN.hpp"

typedef CGAL::Cartesian_d<double> K;

//Comparison
typedef T_Compare_nearest_neighbors_algorithms<K> Compare;

struct Distance
{
public:
  typedef double     FT;
  typedef K::Point_d Point;
  typedef FT         ElementType;
  typedef FT         ResultType;
  typedef bool       is_kdtree_distance;
private:
  static K::Squared_distance_d s_dist;
public:
  inline FT operator()(const Point& p, const Point& q)const{return s_dist(p, q);}
  template <class U, class V>
  inline ResultType accum_dist(const U& a, const V& b, std::size_t)const
  {
    return (a-b)*(a-b);
  }
  template <class Iterator1, class Iterator2>
  inline ResultType operator()(Iterator1 a, Iterator2 b, std::size_t size, ResultType worst_dist = -1)const
  {
    ResultType res = 0;
    for(unsigned i = 0; i < size; i++, a++, b++)
      res += this->accum_dist(*a, *b, size);
    return res;
  }
};
K::Squared_distance_d  Distance::s_dist;

typedef T_Nearest_neighbor_naive<Distance> Nearest_neighbor_naive;
typedef T_ANN_FLANN<Distance, flann::LinearIndexParams>   ANN;

int main( int argc, char **argv )
{
  const unsigned DIMENSION = 2;
  unsigned N = 10000;
  double box_size = 100.;
  if(argc > 1)
    N = atoi(argv[1]);

  Compare compare(DIMENSION, box_size, N);
  Nearest_neighbor_naive naive;
  ANN ann;
  compare(naive, ann, Compare::CONSTRUCTION);
  compare(naive, ann, Compare::NEAREST_QUERY);
  compare(naive, ann, Compare::DYNAMICAL);

  return 0;
};
