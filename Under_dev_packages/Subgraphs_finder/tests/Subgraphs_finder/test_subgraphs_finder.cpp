#include <iostream>

#include <boost/graph/adjacency_list.hpp>
#include <boost/graph/subgraph.hpp>

#include "ABS-core/CADS/Connected_subgraphs_finder.hpp"

typedef boost::adjacency_list<boost::vecS, boost::vecS, boost::undirectedS,
			      boost::no_property,
			      boost::property< boost::edge_index_t, int > >  Graph;
typedef boost::subgraph<Graph>                                               Subgraph;
typedef boost::graph_traits<Graph>::vertex_descriptor                        Vertex;
typedef std::vector<Vertex>                                                  Vertices;
typedef std::vector<Vertices>                                                Vertices_vector;
typedef std::vector<const Subgraph*>                                         All_subgraphs;

typedef CADS::Connected_subgraphs_finder Subgraphs_finder;

int main(int argv, char** argc)
{
  Subgraph G;
  Vertex u = boost::add_vertex(G);
  Vertex v = boost::add_vertex(G);
  Vertex w = boost::add_vertex(G);
  Vertex x = boost::add_vertex(G);
  boost::add_edge(u, v, G);
  boost::add_edge(u, w, G);
  Vertices_vector all_vertices;
  All_subgraphs subgraphs;
  Subgraphs_finder()(G, std::back_inserter(all_vertices));
  std::cout << all_vertices.size() << std::endl;
  for(unsigned i = 0; i < all_vertices.size(); i++)
    subgraphs.push_back(&G.create_subgraph(all_vertices[i].begin(), all_vertices[i].end()));
  
  for(unsigned i = 0; i < subgraphs.size(); i++)
    std::cout << "new subgraph with nb edges: " << boost::num_edges(*subgraphs[i]) << std::endl;
  
}

