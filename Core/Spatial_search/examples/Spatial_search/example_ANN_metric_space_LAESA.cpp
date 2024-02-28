#include<iostream>
#include<math.h>
#include <SBL/GT/ANN_metric_space_LAESA.hpp>

class Point_type
{
public:
  double x;
  double y;
  Point_type(double i, double j) : x(i), y(j){}

  friend std::ostream& operator<<(std::ostream& out, const Point_type& p)
  {
    out << "[" << p.x << " " << p.y << "]";
    return out;
  }
};

class Distance
{
public:
  typedef double FT;
  typedef Point_type Point;

  FT operator()(const Point& p, const Point& q)const
  {
    return sqrt((p.x - q.x)*(p.x - q.x) + (p.y - q.y)*(p.y - q.y));
  }
};



typedef SBL::GT::T_ANN_metric_space_LAESA<Distance> ANN;

int main( int argc, char **argv ){

  
  Distance dist;
  ANN query(dist);

  unsigned n = 0;
  unsigned recompute = 1;
  for(double i = 0; i < 1000; i++)
    for(double j = 0; j < 1000; j++)
      {
	query.add_new_point(Point_type(i, j));
	n++;
	if(n == recompute)
	  {
	    std::cout << "Reset data structure of " << n << " points." << std::endl;
	    recompute *= 2;
	    unsigned recompute_pivots = n < 4 ? 1 : 4;
	    query.reset(recompute_pivots);
	  }
      }

  std::cout << "Pivots: " << std::endl;
  for(ANN::Pivots_iterator it = query.pivots_begin(); it != query.pivots_end(); it++)
    std::cout << *it << std::endl;


  std::cout << "Nearest Neighbor of [50, 50]: " <<  query(Point_type(50, 50), true) << std::endl;

  std::vector<Point_type> results;
  query.set_query_type(ANN::ANN_BY_K);
  query.set_number_of_neighbors(10);
  query(Point_type(50, 50), true, std::back_inserter(results)); 
  std::cout << "10 Nearest Neighbors of [50, 50]: " << std::endl;
  for(unsigned i = 0; i < results.size(); i++)
    std::cout <<  results[i] << std::endl;

  results.clear();
  query.set_query_type(ANN::ANN_BY_RANGE);
  query.set_range(3);
  query(Point_type(50, 50), true, std::back_inserter(results)); 
  std::cout << "Nearest Neighbors of [50, 50] at range 3: " << std::endl;
  for(unsigned i = 0; i < results.size(); i++)
    std::cout <<  results[i] << std::endl;

  return 0;
};
