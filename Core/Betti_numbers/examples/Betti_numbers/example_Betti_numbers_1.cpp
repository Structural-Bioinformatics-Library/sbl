#include <iostream>
#include <fstream>

#include <SBL/GT/Betti_numbers_1.hpp>

typedef boost::adjacency_list<boost::vecS, boost::vecS, boost::undirectedS> Graph;
typedef boost::graph_traits<Graph>::vertex_descriptor                       Vertex;
typedef SBL::GT::T_Betti_numbers_1<Graph>                        Betti_numbers_1;

int main(int argc, char *argv[])
{

  Graph G;

  Vertex u = boost::add_vertex(G);
  Vertex v = boost::add_vertex(G);
  Vertex w = boost::add_vertex(G);
  Vertex x = boost::add_vertex(G);
  //boost::add_vertex(G);

  Betti_numbers_1 betti;
  Betti_numbers_1::result_type res = betti(G);
  std::cout << "four vertices, Betti numbers: "  << res.get<0>() << " " << res.get<1>() << std::endl;
  boost::add_edge(u, v, G);
  res = betti(G);
  std::cout << "four vertices, one edge, Betti numbers: "  << res.get<0>() << " " << res.get<1>() << std::endl;
  boost::add_edge(u, w, G);
  res = betti(G);
  std::cout << "four vertices, two edges, Betti numbers: "  << res.get<0>() << " " << res.get<1>() << std::endl;
  boost::add_edge(v, w, G);
  res = betti(G);
  std::cout << "four vertices, three edges, one cycle, Betti numbers: "  << res.get<0>() << " " << res.get<1>() << std::endl;
  

  boost::add_edge(u, x, G);
  boost::add_edge(v, x, G);
  boost::add_edge(w, x, G);
  res = betti(G);

  std::cout << "four vertices, six edges, three cycle, Betti numbers: "  << res.get<0>() << " " << res.get<1>() << std::endl;


  return 0;
}
