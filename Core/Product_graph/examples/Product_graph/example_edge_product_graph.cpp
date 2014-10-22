#include <SBL/CADS/Product_graph_traits.hpp>
#include <SBL/CADS/Product_graph_builder.hpp>
#include <iostream>
#include <fstream>

typedef boost::adjacency_list<boost::vecS, boost::vecS, boost::undirectedS> Graph;
typedef boost::graph_traits<Graph>::vertex_descriptor                       Vertex;

typedef SBL::CADS::T_Edge_product_graph_traits<Graph>    Product_graph_traits;
typedef Product_graph_traits::Product_graph              Product_graph;

//Any pair of edge is a product vertex
typedef SBL::CADS::Is_product_vertex_default             Is_product_vertex;

//Is a product edge if two edges are adjacent in G1 <=> two edges are adjacent in G2
class Is_product_edge
{ 
public:
  template <class Element1, class Element2>
  inline bool operator()(Element1 u1, Element1 v1, Element2 u2, Element2 v2, const Graph& G1, const Graph& G2)const
  { 
    bool is_adjacent_1 = 
      boost::source(u1, G1) == boost::source(v1, G1) || boost::target(u1, G1) == boost::target(v1, G1) ||
      boost::source(u1, G1) == boost::target(v1, G1) || boost::target(u1, G1) == boost::source(v1, G1);
    bool is_adjacent_2 = 
      boost::source(u2, G2) == boost::source(v2, G2) || boost::target(u2, G2) == boost::target(v2, G2) ||
      boost::source(u2, G2) == boost::target(v2, G2) || boost::target(u2, G2) == boost::source(v2, G2);
    return is_adjacent_1 == is_adjacent_2;
  }
};

typedef SBL::CADS::T_Edge_product_graph_builder
<Product_graph_traits, Is_product_vertex, Is_product_edge>Product_graph_builder;

int main(int argv, char* argc[])
{ 
  if(argv < 3) return -1;

  Graph G1;
  std::vector<Vertex> vertices1;
  std::ifstream in1(argc[1]);;
  while(!in1.eof())
    {
      unsigned i, j;
      in1 >> i; if(in1.eof()) continue; 
      in1 >> j; if(in1.eof()) continue; 
      while(boost::num_vertices(G1) <= std::max(i, j))
	vertices1.push_back(boost::add_vertex(G1));
      boost::add_edge(vertices1[i], vertices1[j], G1);
    }
  in1.close();

  Graph G2;
  std::vector<Vertex> vertices2;
  std::ifstream in2(argc[2]);;
  while(!in2.eof())
    {
      unsigned i, j;
      in2 >> i; if(in2.eof()) continue; 
      in2 >> j; if(in2.eof()) continue; 
      while(boost::num_vertices(G2) <= std::max(i, j))
	vertices2.push_back(boost::add_vertex(G2));
      boost::add_edge(vertices2[i], vertices2[j], G2);
    }
  in2.close();

  Product_graph P;
  Product_graph_builder builder;
  builder(G1, G2, P);

  std::cout << "number of vertices in product graph: " << boost::num_vertices(P) << std::endl;
  std::cout << "number of edges in product graph: " << boost::num_edges(P) << std::endl;
  return 0;
}
