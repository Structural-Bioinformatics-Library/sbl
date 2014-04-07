
#include <ABS-core/CADS/Product_graph_traits.hpp>
#include <ABS-core/CADS/Product_graph_builder.hpp>

typedef boost::adjacency_list<boost::vecS, boost::vecS, boost::undirectedS> Graph;

typedef CADS::T_Vertex_product_graph_traits<Graph>  Product_graph_traits;
typedef Product_graph_traits::Product_graph         Product_graph;

struct Is_product_vertex
{ 
  template <class Element>
  inline bool operator()(Element u, Element v, const Graph& G1, const Graph& G2)const
  { 
    return u == v;
  }
};

struct Is_product_edge
{ 
  template <class Element>
  inline bool operator()(Element u1, Element v1, Element u2, Element v2, const Graph& G1, const Graph& G2)const
  { 
    return boost::edge(u1, v1, G1).second == boost::edge(u2, v2, G2).second;
  }
};

  typedef CADS::T_Vertex_product_graph_builder<Product_graph_traits, 
					       Is_product_vertex, 
					       Is_product_edge>                   Product_graph_builder;
int main()
{ 
  Graph G1;
  Product_graph_traits::Element_type_1 u1 = boost::add_vertex(G1);
  Product_graph_traits::Element_type_1 v1 = boost::add_vertex(G1);
  Product_graph_traits::Element_type_1 w1 = boost::add_vertex(G1);
  boost::add_edge(u1, v1, G1);
  boost::add_edge(u1, w1, G1);
  Graph G2;
  Product_graph_traits::Element_type_2 u2 = boost::add_vertex(G2);
  Product_graph_traits::Element_type_2 v2 = boost::add_vertex(G2);
  Product_graph_traits::Element_type_2 w2 = boost::add_vertex(G2);
  boost::add_edge(u2, v2, G2);
  boost::add_edge(u2, w2, G2);
  boost::add_edge(v2, w2, G2);
  Product_graph P;

  Product_graph_builder builder;
  builder(G1, G2, P);

  std::cout << "number of vertices in product graph: " << boost::num_vertices(P) << std::endl;
  std::cout << "number of edges in product graph: " << boost::num_edges(P) << std::endl;
  return 0;
}
