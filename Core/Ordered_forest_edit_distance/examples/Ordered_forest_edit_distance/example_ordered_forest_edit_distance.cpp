#include "ABS-core/CADS/Ordered_forest_edit_distance.hpp"
#include <boost/graph/adjacency_list.hpp>
#include <iostream>

typedef boost::adjacency_list<boost::vecS, boost::vecS, boost::bidirectionalS> Forest;
typedef boost::graph_traits<Forest>::vertex_descriptor           Vertex;

struct Get_cost
{ 
  typedef int FT;

  FT operator()(Vertex u, const Forest& F)const
  { 
    return 1;
  }

  FT operator()(Vertex u, Vertex v, const Forest& F1, const Forest& F2)const
  { 
    if(boost::out_degree(u, F1) < boost::out_degree(v, F2))
      return (boost::out_degree(v, F2) - boost::out_degree(u, F1));
    else
      return (boost::out_degree(u, F1) - boost::out_degree(v, F2));
  }
};

typedef CADS::T_Ordered_forest_edit_distance<Forest, Get_cost> OFED;

int main()
{ 
  Forest F1;
  Vertex u1 = boost::add_vertex(F1);
  Vertex v1 = boost::add_vertex(F1);
  Vertex w1 = boost::add_vertex(F1);
  Vertex t1 = boost::add_vertex(F1);
  Vertex s1 = boost::add_vertex(F1);
  boost::add_edge(u1, v1, F1);
  boost::add_edge(u1, w1, F1);
  boost::add_edge(t1, s1, F1);

  Forest F2;
  Vertex u2 = boost::add_vertex(F2);
  Vertex v2 = boost::add_vertex(F2);
  Vertex w2 = boost::add_vertex(F2);
  Vertex t2 = boost::add_vertex(F2);
  Vertex s2 = boost::add_vertex(F2);
  boost::add_edge(u2, v2, F2);
  boost::add_edge(u2, w2, F2);
  boost::add_edge(v2, t2, F2);
  boost::add_edge(v2, s2, F2);

  // Forest F1;
  // Vertex u1 = boost::add_vertex(F1);
  // Vertex v1 = boost::add_vertex(F1);
  // Vertex w1 = boost::add_vertex(F1);
  // boost::add_edge(u1, v1, F1);
  // boost::add_edge(u1, w1, F1);

  // Forest F2;
  // Vertex u2 = boost::add_vertex(F2);
  // Vertex v2 = boost::add_vertex(F2);
  // Vertex w2 = boost::add_vertex(F2);

  OFED ofed;

  std::vector<OFED::Edit_unit_path> path;

  ofed(F1, F2, std::back_inserter(path));
  int total = 0;
  for(unsigned i = 0; i < path.size(); i++)
    {  
    switch(path[i].get<0>())
      {  
      case OFED::INSERTION: std::cout << "Inserting " << path[i].get<1>() << " for cost " <<  path[i].get<3>() << std::endl; break;
      case OFED::DELETION : std::cout << "Deleting "  << path[i].get<1>() << " for cost " <<  path[i].get<3>() << std::endl; break;
      case OFED::MORPHING : std::cout << "Morphing "  << path[i].get<1>() << " into " << path[i].get<2>() << " for cost " <<  path[i].get<3>() << std::endl; break;
      }  
    total +=  path[i].get<3>();
    }  

  std::cout << "cost: " << total << std::endl;

  return 0;
}
