#include<iostream>
#include<math.h>
#include "ABS-core/CADS/KNN_for_metric_space.hpp"
#include "ABS-core/CADS/Distance_with_union_find.hpp"

#include <boost/graph/adjacency_list.hpp>

struct Vertex_property
{
 double x;
 double y;
};

typedef boost::adjacency_list<boost::vecS, boost::vecS, boost::undirectedS, Vertex_property, boost::no_property> Graph;

typedef boost::graph_traits<Graph>  Graph_traits;

typedef Graph_traits::vertex_descriptor Point;

typedef Graph_traits::edge_descriptor Edge;

struct Distance_base
{
  typedef double FT;

  Graph* graph;

  FT operator()(const Point& p, const Point& q)const
  {
    double xp = (*graph)[p].x;
    double yp = (*graph)[p].y;
    double xq = (*graph)[q].x;
    double yq = (*graph)[q].y;

    return sqrt((xp - xq)*(xp - xq) + (yp - yq)*(yp - yq));
  }
};

typedef CADS::T_Distance_with_union_find<Distance_base> Distance;

typedef CADS::T_KNN_for_metric_space<Point, Distance>   KNN_for_metric_space;

int main(int argv, char* argc[])
{

  //Constructing a graph
  Graph G;
  Point p;
  p = boost::add_vertex(G);
  G[p].x = 0; G[p].y = 0;
  p = boost::add_vertex(G);
  G[p].x = 1; G[p].y = 1;
  p = boost::add_vertex(G);
  G[p].x = 0; G[p].y = 1;
  p = boost::add_vertex(G);
  G[p].x = 1; G[p].y = 0;
  p = boost::add_vertex(G);
  G[p].x = 0.5; G[p].y = 0.5;
  p = boost::add_vertex(G);
  G[p].x = 0; G[p].y = 0.5;
  p = boost::add_vertex(G);
  G[p].x = 0.5; G[p].y = 0;
  p = boost::add_vertex(G);
  G[p].x = 1; G[p].y = 0.5;
  p = boost::add_vertex(G);
  G[p].x = 0.5; G[p].y = 1;
  p = boost::add_vertex(G);
  G[p].x = 0.2; G[p].y = 0.2;
  
  boost::add_edge(0, 1, G).first;
  boost::add_edge(0, 2, G).first;
  boost::add_edge(2, 3, G).first;
  boost::add_edge(3, 5, G).first;
  boost::add_edge(4, 6, G).first;
  boost::add_edge(6, 7, G).first;
  boost::add_edge(7, 4, G).first;
  boost::add_edge(8, 9, G).first;

  //Constructing the base distance, depending on the graph
  Distance_base distance_base;
  distance_base.graph = &G;

  //Constructing the distance enriched by union find, and making the sets
  Distance distance(distance_base);
  distance.add_points(boost::num_vertices(G));
  for(Graph_traits::edge_iterator it = boost::edges(G).first; it != boost::edges(G).second; it++)
        distance.union_point_sets(boost::source(*it, G), boost::target(*it, G));

  //Constructing the knn engine. Note that we use the union find
  //information just after the construction of the pivots. After, we
  //want an infinite distance for points in the same c.c.
  KNN_for_metric_space knn(distance);
  distance.set_infinite_in_diff_cc_mode();
  knn.build(boost::vertices(G).first, boost::vertices(G).second, distance.get_number_of_point_sets());

  std::cout << "Nearest neighbor of v0: " << knn.nearest_neighbor_of_point(p) << std::endl; 
  distance.set_infinite_in_same_cc_mode();
  std::cout << "Nearest neighbor of v0: " << knn.nearest_neighbor_of_point(p) << std::endl; 



  return 0;
};
