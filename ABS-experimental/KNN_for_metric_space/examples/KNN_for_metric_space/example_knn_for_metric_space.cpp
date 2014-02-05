#include<iostream>
#include<math.h>
#include "ABS-core/CADS/KNN_for_metric_space.hpp"

struct Point
{
  static int dim;

  double x;
  double y;
  Point(double i, double j) : x(i), y(j){}

  friend std::ostream& operator<<(std::ostream& out, const Point& p)
  {
    out << "[" << p.x << " " << p.y << "]";
    return out;
  }
};

struct Distance
{
  typedef double NT;

  NT operator()(const Point& p, const Point& q)const
  {
    return sqrt((p.x - q.x)*(p.x - q.x) + (p.y - q.y)*(p.y - q.y));
  }
};



typedef CADS::T_KNN_for_metric_space<Point, Distance> KNN_for_metric_space;

int main( int argc, char **argv ){

  
  Distance dist;
  KNN_for_metric_space knn(dist);
  // knn.set_looseness(10);

  unsigned n = 0;
  unsigned recompute = 1;
  for(double i = 0; i < 1000; i++)
    for(double j = 0; j < 1000; j++)
      {
	unsigned index = knn.add_new_point(Point(i, j));
	n++;
	if(n == recompute)
	  {
	    std::cout << n << std::endl;
	    recompute *= 2;
	    unsigned recompute_pivots = n < 4 ? 1 : 4;
	    Point p = knn[knn.nearest_neighbor_of_index(index, recompute_pivots)];
	  }
	// else
	//   Point p = knn[knn.nearest_neighbor_of_index(index)];
      }

  std::cout << "Pivots: " << std::endl;
  for(KNN_for_metric_space::Index_iterator 
	it = knn.pivots_begin(); it != knn.pivots_end(); it++)
    std::cout << knn.get_point_of_index(*it) << std::endl;


  std::cout << "Nearest Neighbor of [50, 50]: " <<  knn.get_point_of_index(knn.nearest_neighbor_of_index(knn.get_point_index(Point(50, 50)))) << std::endl;

  std::vector<unsigned> results;
  knn.k_nearest_neighbors_of_index(knn.get_point_index(Point(50, 50)), 10, std::back_inserter(results)); 
  std::cout << "10 Nearest Neighbors of [50, 50]: " << std::endl;
  for(unsigned i = 0; i < results.size(); i++)
    std::cout <<  knn.get_point_of_index(results[i]) << std::endl;

  results.clear();
  knn.nearest_neighbors_by_range_of_index(knn.get_point_index(Point(50, 50)), 3, std::back_inserter(results)); 
  std::cout << "Nearest Neighbors of [50, 50] at range 3.: " << std::endl;
  for(unsigned i = 0; i < results.size(); i++)
    std::cout << knn.get_point_of_index(results[i]) << std::endl;
  return 0;
};
