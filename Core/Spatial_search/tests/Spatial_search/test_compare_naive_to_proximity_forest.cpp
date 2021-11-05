#include <CGAL/Cartesian_d.h>
#include <iostream>
#include <fstream>
#include <random>
#include <SBL/GT/ANN_compare_algorithms.hpp>
#include <SBL/GT/ANN_metric_space_proximity_tree.hpp>
#include <SBL/GT/ANN_meta.hpp>
#include <SBL/GT/ANN_FLANN_wrapper.hpp>

typedef CGAL::Cartesian_d<double> K;
using namespace SBL;
class Is_lower_point
{
public:
  bool operator()(const K::Point_d& p, const K::Point_d& q)
  {
    for(unsigned i = 0; i < p.dimension(); i++)
      if(p[i] < q[i])
	return true;
      else if(p[i] > q[i])
	return false;
    return false;
  }
};

//Comparison
typedef SBL::GT::T_ANN_compare_algorithms<K> Compare;

class Distance
{
public:
  typedef double     FT;
  typedef K::Point_d Point;
  typedef FT         ElementType;
  typedef FT         ResultType;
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

class Get_point
{
public:
  flann::Matrix<double> operator()(const K::Point_d& p)const
  {
    flann::Matrix<double> M(new double[p.dimension()], 1, p.dimension());
    for(unsigned i = 0; i < p.dimension(); i++)
      M[0][i] = p[i];
    return M;
  }
  template <class InputIterator>
  flann::Matrix<double> operator()(InputIterator begin, InputIterator end)const
  {
    unsigned n = std::distance(begin, end);
    flann::Matrix<double> M(new double[n*begin->dimension()], n, begin->dimension());

    unsigned i = 0;
    for(InputIterator it = begin; it != end; it++, i++)
      for(unsigned j = 0; j < (*it).dimension(); j++)
	M[i][j] = (*it)[j];
    return M;
  }
};

typedef SBL::GT::T_ANN_metric_space_proximity_tree<Distance>    ANN_proximity_tree;
typedef SBL::GT::T_ANN_meta<ANN_proximity_tree, Is_lower_point> ANN1;
typedef SBL::GT::T_ANN_FLANN_wrapper<Distance, Get_point>       ANN2;

int main( int argc, char **argv )
{
  if(argc < 1)
    return 0;

  int n = -1;
  if(argc >= 2)
    n = atoi(argv[2]);

  std::ifstream in(argv[1]);
  std::vector<K::Point_d> points;
  while(!in.eof())
    {
      double x, y, z;
      in >> x >> y >> z;
      if(in.eof())
	continue;
      points.push_back(K::Point_d(x, y, z, 1.));
    }
  in.close();
  
  std::srand(time(NULL));
  std::shuffle(points.begin(), points.end(), std::mt19937(std::random_device()()));
  std::vector<K::Point_d>::iterator end = points.begin();
  if(n > 0)
    std::advance(end, n);
  else
    end = points.end();
  Compare compare(points.begin(), end);
  

  ANN1 ann1(15);
  ANN_proximity_tree::set_bucket_maximal_size(15);
  ANN2 ann2;

  compare(ann1, ann2, Compare::CONSTRUCTION);
  compare(ann1, ann2, Compare::NEAREST_QUERY);
  compare(ann1, ann2, Compare::DYNAMICAL);

  return 0;
};
