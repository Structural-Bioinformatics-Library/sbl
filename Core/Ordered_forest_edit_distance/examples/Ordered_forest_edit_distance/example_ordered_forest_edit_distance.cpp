#include <SBL/CADS/Ordered_forest_edit_distance.hpp>
#include <boost/graph/adjacency_list.hpp>
#include <iostream>
#include <fstream>

typedef boost::adjacency_list<boost::vecS, boost::vecS, boost::bidirectionalS> Forest;
typedef boost::graph_traits<Forest>::vertex_descriptor                         Vertex;

class Get_cost
{ 
public:
  typedef int FT;

  FT operator()(Vertex u, const Forest& F)const{return 1;}
  FT operator()(Vertex u, Vertex v, const Forest& F1, const Forest& F2)const{ 
    if(boost::out_degree(u, F1) < boost::out_degree(v, F2))
      return (boost::out_degree(v, F2) - boost::out_degree(u, F1));
    else
      return (boost::out_degree(u, F1) - boost::out_degree(v, F2));
  }
};

typedef SBL::CADS::T_Ordered_forest_edit_distance<Forest, Get_cost>             OFED;

int main(int argv, char* argc[])
{ 
  if(argv < 3) return -1;

  Forest F1;
  std::vector<Vertex> vertices1;
  std::ifstream in1(argc[1]);;
  while(!in1.eof())
    {
      unsigned i, j;
      in1 >> i; if(in1.eof()) continue; 
      in1 >> j; if(in1.eof()) continue; 
      while(boost::num_vertices(F1) <= std::max(i, j))
	vertices1.push_back(boost::add_vertex(F1));
      boost::add_edge(vertices1[i], vertices1[j], F1);
    }
  in1.close();

  Forest F2;
  std::vector<Vertex> vertices2;
  std::ifstream in2(argc[2]);;
  while(!in2.eof())
    {
      unsigned i, j;
      in2 >> i; if(in2.eof()) continue; 
      in2 >> j; if(in2.eof()) continue; 
      while(boost::num_vertices(F2) <= std::max(i, j))
	vertices2.push_back(boost::add_vertex(F2));
      boost::add_edge(vertices2[i], vertices2[j], F2);
    }
  in2.close();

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
