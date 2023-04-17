#include <iostream>
#include <stdlib.h>
#include <boost/graph/adjacency_list.hpp>


typedef double WeightType;

struct NodeProperty{
  bool is_landmark;
  int some_info;
};

typedef boost::adjacency_list < boost::vecS, boost::vecS, boost::undirectedS,NodeProperty, boost::property<boost::edge_weight_t, WeightType>  > Graph;
typedef typename boost::graph_traits<Graph>::vertex_descriptor                              vertex_descriptor;
typedef typename boost::graph_traits<Graph>::edge_descriptor                              edge_descriptor;

class Landmark_functor {
public:
  bool operator()(vertex_descriptor v, Graph& G)const {
    return G[v].is_landmark;
  }
};

#include <SBL/CADS/Dijkstra_shortest_paths_with_landmarks.hpp>
typedef SBL::CADS::T_Dijkstra_shortest_paths_with_landmarks<Graph, Landmark_functor>  Dijkstra;

#include  <fstream>

int test1()
{
  Graph g;
  edge_descriptor e;
  
  e = boost::add_edge(0, 1, g).first;
  boost::put(boost::edge_weight, g, e, 1);
  e = boost::add_edge(1, 2, g).first;
  boost::put(boost::edge_weight, g, e, 1.5);
  e = boost::add_edge(1, 3, g).first;
  boost::put(boost::edge_weight, g, e, 2.5);
  e = boost::add_edge(1, 4, g).first;
  boost::put(boost::edge_weight, g, e, 3.5);
  e = boost::add_edge(2, 4, g).first;
  boost::put(boost::edge_weight, g, e, 100);

  e = boost::add_edge(3, 4, g).first;
  boost::put(boost::edge_weight, g, e, 0.1);
  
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

  unsigned k=3;
  boost::vector_property_map<unsigned> pred(boost::num_vertices(g));
  boost::vector_property_map<double> dist(boost::num_vertices(g));
  Dijkstra dijkstra;
  dijkstra(g, 4, pred, dist);
  
  std::cout << Dijkstra::count_landmarks(g) << std::endl;

  std::vector<edge_descriptor> path;
  Dijkstra::get_shortest_path_to_landmark(g, 4, 1, pred, std::back_inserter(path));
  std::cout << path.size() << std::endl;

  return 0;
}


int main(int argc, char *argv[])
{
  test1();
}
