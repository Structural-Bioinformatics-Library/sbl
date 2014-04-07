#include "ABS-core/CADS/Nearest_neighbors_graph_builder.hpp"
#include "ABS-core/CADS/ANN_metric_space_proximity_tree.hpp"
#include "ABS-core/CADS/ANN_meta.hpp"
#include <iostream>
 

struct Point_type
{
  double x;
  double y;
  Point_type(void) : x(0), y(0){}
  Point_type(const Point_type& p) : x(p.x), y(p.y){}
  Point_type(double i, double j) : x(i), y(j){}

  friend std::ostream& operator<<(std::ostream& out, const Point_type& p)
  {
    out << "[" << p.x << " " << p.y << "]";
    return out;
  }
};

typedef boost::property<boost::edge_weight_t, double>                                             Edge_property;
typedef boost::adjacency_list<boost::vecS, boost::vecS, boost::undirectedS, Point_type, Edge_property> Graph;
typedef boost::graph_traits<Graph>::vertex_descriptor                                             Vertex;

struct Distance
{
  typedef double FT;
  typedef Vertex Point;
  Graph* m_G;
  Distance(void):m_G(NULL){}
  Distance(Graph& G):m_G(&G){}
  FT operator()(Vertex p, Vertex q)const
  {
    return sqrt(((*this->m_G)[p].x - (*this->m_G)[q].x)*((*this->m_G)[p].x - (*this->m_G)[q].x) + ((*this->m_G)[p].y - (*this->m_G)[q].y)*((*this->m_G)[p].y - (*this->m_G)[q].y));
  }
};

typedef CADS::T_ANN_metric_space_proximity_tree<Distance>      ANN_proximity_tree;
typedef CADS::T_ANN_meta<ANN_proximity_tree>                   ANN;
typedef CADS::Nearest_neighbors_graph_builder_with_edge_weight NNG_builder;

int main(){

  std::vector<Point_type> points;
  for(double i = 0; i < 1000; i++)
    for(double j = 0; j < 1000; j++)
      points.push_back(Point_type(i, j));

  Graph G;
  NNG_builder builder;
  builder(points.begin(), points.end(), G);

  Distance dist(G);
  ANN query(dist);

  query.set_query_type(ANN::ANN_BY_K);
  query.set_number_of_neighbors(4);
  query.insert(boost::vertices(G).first, boost::vertices(G).second);

  builder(query, G);

  std::cout << "G has " << boost::num_vertices(G) << " vertices and " 
	    << boost::num_edges(G) << " edges." << std::endl;
  return 0;
}
