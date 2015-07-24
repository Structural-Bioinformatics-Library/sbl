#include<iostream>
#include<math.h>
#include <SBL/CADS/ANN_metric_space_proximity_tree.hpp>
#include <SBL/CADS/ANN_meta.hpp>

class Point_type
{
public:
  int x;
  int y;
  Point_type(int i = 0, int j = 0) : x(i), y(j){}

  friend std::ostream& operator<<(std::ostream& out, const Point_type& p)
  {
    out << "[" << p.x << " " << p.y << "]";
    return out;
  }

  friend bool operator<(const Point_type& p, const Point_type& q)
  {
    return (p.x < q.x) or ((p.x == q.x) and (p.y < q.y)); 
  }

};

class Distance
{
public:
  typedef int     FT;
  typedef Point_type Point;

  FT operator()(const Point& p, const Point& q)const
  {
    return (p.x - q.x)*(p.x - q.x) + (p.y - q.y)*(p.y - q.y);
  }
};



typedef SBL::CADS::T_ANN_metric_space_proximity_tree<Distance> ANN_proximity_tree;
typedef SBL::CADS::T_ANN_meta<ANN_proximity_tree>              ANN;

int main( int argc, char **argv ){

  ANN query;
  unsigned n = 0;
  unsigned recompute = 1;

  std::list<Point_type> points;
  for(int i = 0; i < 1000; i++)
    for(int j = 0; j < 100; j++)
      points.push_back(Point_type(i, j));

  query.insert(points.begin(), points.end());
  std::cout << "Nearest Neighbor of [50, 50]: " <<  query(Point_type(50, 50)) << std::endl;

  std::vector<Point_type> results;
  query.set_query_type(ANN_proximity_tree::ANN_BY_K);
  query.set_number_of_neighbors(10);
  query(Point_type(50, 50), std::back_inserter(results)); 
  std::cout << "10 Nearest Neighbors of [50, 50]: " << std::endl;
  for(unsigned i = 0; i < results.size(); i++)
    std::cout <<  results[i] << std::endl;

  results.clear();
  query.set_query_type(ANN_proximity_tree::ANN_BY_RANGE);
  query.set_range(3);
  query(Point_type(50, 50), std::back_inserter(results)); 
  std::cout << "Nearest Neighbors of [50, 50] at range 3: " << std::endl;
  for(unsigned i = 0; i < results.size(); i++)
    std::cout <<  results[i] << std::endl;

  return 0;
};
