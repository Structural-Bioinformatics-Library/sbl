#include <CGAL/Cartesian_d.h>
#include "Compare_nearest_neighbors_algorithms.hpp"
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

typedef T_ANN_FLANN<Distance, flann::LinearIndexParams>   ANN1;
typedef T_ANN_FLANN<Distance, flann::KDTreeSingleIndexParams>   ANN2;
//typedef T_ANN_FLANN<Distance, flann::AutotunedIndexParams>   ANN2;

int main( int argc, char **argv )
{
  const unsigned DIMENSION = 207;
  unsigned N = 100000;
  double box_size = 100.;
  if(argc > 1)
    N = atoi(argv[1]);

  Compare compare(DIMENSION, box_size, N);
  ANN1 ann2; 
  ANN2 ann1(1, flann::KDTreeSingleIndexParams(), flann::SearchParams(flann::FLANN_CHECKS_UNLIMITED, 10));
  //ANN2 ann2(1, flann::AutotunedIndexParams(1, 0.5, -1, 1));
  //ANN2 ann1(1, flann::AutotunedIndexParams(1), flann::SearchParams(flann::FLANN_CHECKS_AUTOTUNED));
  compare(ann1, ann2, Compare::CONSTRUCTION);
  compare(ann1, ann2, Compare::NEAREST_QUERY);
  compare(ann1, ann2, Compare::DYNAMICAL);

  return 0;
};
