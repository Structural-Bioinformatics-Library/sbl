#include <iostream>
#include <stdlib.h>
#include <boost/graph/adjacency_list.hpp>


typedef double WeightType;

struct NodeProperty{
  bool is_landmark;
  int some_info;
};

typedef boost::adjacency_list < boost::vecS, boost::vecS, boost::undirectedS,NodeProperty, WeightType  > Graph;
typedef typename boost::graph_traits<Graph>::vertex_descriptor                              vertex_descriptor;
typedef typename boost::graph_traits<Graph>::edge_descriptor                              edge_descriptor;

struct Landmark_functor {

    bool operator()(NodeProperty n) {
        return n.is_landmark;
    }
};

struct LandmarkInfo_functor {

    int operator()(NodeProperty n) {
        return n.some_info;
    }
};


#include <SBL/CADS/Dijkstra_shortest_paths_with_landmarks.hpp>
typedef SBL::CADS::T_Geodesic_distances_generation<Graph, Landmark_functor, LandmarkInfo_functor >  Geodesic_distances_generation;

#include  <fstream>

int test1()
{
  Graph g;
  edge_descriptor e;
  
  e = boost::add_edge(0, 1, g).first;
  g[e] = 1;
  e = boost::add_edge(1, 2, g).first;
  g[e] = 1.5;
  e = boost::add_edge(1, 3, g).first;
  g[e] = 2.5;
  e = boost::add_edge(1, 4, g).first;
  g[e] = 3.5;
  e = boost::add_edge(2, 4, g).first;
  g[e] = 100;

  e = boost::add_edge(3, 4, g).first;
  g[e] = 0.1;

  
  g[boost::vertex(0,g)].is_landmark=false;
  g[boost::vertex(1,g)].is_landmark=true;
  g[boost::vertex(2,g)].is_landmark=true;
  g[boost::vertex(3,g)].is_landmark=true;
  g[boost::vertex(4,g)].is_landmark=true;

  g[boost::vertex(0,g)].some_info=111;
  g[boost::vertex(1,g)].some_info=222;
  g[boost::vertex(2,g)].some_info=333;
  g[boost::vertex(3,g)].some_info=444;
  g[boost::vertex(4,g)].some_info=555;

  
  Geodesic_distances_generation distances(g);

  unsigned k=3;
  
  std::ofstream out_distances("distances.dat");
  std::ofstream out_info_and_distances("info_and_distances.dat");
  distances.k_dijkstra_on_landmarks(k, out_distances, out_info_and_distances);
  
  
  
}


int main(int argc, char *argv[])
{
  test1();
}
