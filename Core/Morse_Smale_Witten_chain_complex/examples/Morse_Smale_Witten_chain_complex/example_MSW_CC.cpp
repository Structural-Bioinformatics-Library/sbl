#include <SBL/GT/Morse_Smale_Witten_chain_complex_from_NNG_builder.hpp>
#include <SBL/GT/Morse_Smale_Witten_chain_complex.hpp>
#include <boost/graph/adjacency_list.hpp>
#include <iostream>
#include <fstream>
#include <boost/archive/xml_oarchive.hpp>
#include <boost/archive/xml_iarchive.hpp>

typedef boost::adjacency_list<boost::vecS, boost::vecS, boost::undirectedS, int> Graph;
typedef boost::graph_traits<Graph>::vertex_descriptor                               Vertex;

struct Get_height
{
  typedef int    FT;
  typedef Vertex Point;
  const Graph* G;
  int operator()(Vertex u)const
  {
    return (*G)[u];
  }
};

typedef SBL::GT::T_Morse_Smale_Witten_chain_complex_from_NNG_builder<Graph, Get_height> MSW_builder;
typedef MSW_builder::Morse_Smale_Witten_chain_complex  MSW_CC;

int main(int argc, char *argv[]){

  int n = 0;
  int m = 0;
  if(argc > 1)
    n = atoi(argv[1]);
  if(argc > 2)
    m = atoi(argv[2]);

  std::cout << "Landscape is: " << std::endl;
  std::cout << "\\     _" << std::endl;
  std::cout << " \\   / \\   _             _" << std::endl;
  std::cout << "  \\_/   \\_/ \\       _   / \\ " << std::endl;
  std::cout << "             \\     / \\_/   \\ " << std::endl;
  std::cout << "              \\   /         \\ " << std::endl;
  std::cout << "               \\_/           \\ " << std::endl;
  std::cout << "                              \\_/ " << std::endl;

  std::cout << "   0  1  2 3    4   5 6  7     8" << std::endl;

  Graph G;
  Get_height height; height.G = &G;

  Vertex u_0 = boost::add_vertex(4, G);
  Vertex u_1 = boost::add_vertex(6, G);
  Vertex u_2 = boost::add_vertex(4, G);
  Vertex u_3 = boost::add_vertex(5, G);
  Vertex u_4 = boost::add_vertex(1, G);
  Vertex u_5 = boost::add_vertex(4, G);
  Vertex u_6 = boost::add_vertex(3, G);
  Vertex u_7 = boost::add_vertex(5, G);
  Vertex u_8 = boost::add_vertex(0, G);

  boost::add_edge(u_0, u_1, G);
  boost::add_edge(u_1, u_2, G);
  boost::add_edge(u_2, u_3, G);
  boost::add_edge(u_3, u_4, G);
  boost::add_edge(u_4, u_5, G);
  boost::add_edge(u_5, u_6, G);
  boost::add_edge(u_6, u_7, G);
  boost::add_edge(u_7, u_8, G);

  MSW_builder builder;
  MSW_CC MSW;

  builder(G, MSW, height);
  for(MSW_CC::Critical_vertices_of_same_index_iterator it = MSW.critical_vertices_begin(1);  it != MSW.critical_vertices_end(1); it++)
    {
      std::cout << "Saddle " << MSW.get_critical_point(*it)  << " incident to minima:";
      for(MSW_CC::Faces_iterator jt = MSW.faces_begin(*it);  jt != MSW.faces_end(*it); jt++)
	std::cout << " " << MSW.get_critical_point(*jt);
      std::cout << std::endl;
    }

  MSW.cancel_pairs(n);

  std::cout << "After simplification..." << std::endl;
  for(MSW_CC::Critical_vertices_of_same_index_iterator it = MSW.critical_vertices_begin(1);  it != MSW.critical_vertices_end(1); it++)
    {
      std::cout << "Saddle " << MSW.get_critical_point(*it)  << " incident to minima:";
      for(MSW_CC::Faces_iterator jt = MSW.faces_begin(*it);  jt != MSW.faces_end(*it); jt++)
	std::cout << " " << MSW.get_critical_point(*jt);
      std::cout << std::endl;
    }


  std::cout << "Number of remaining minima / saddles: " << MSW.get_number_of_critical_vertices(0) << " / " << MSW.get_number_of_critical_vertices(1) << std::endl;


  std::vector<std::vector<Vertex> > clusters;
  MSW.get_sublevelsets(m, std::back_inserter(clusters));
  for(unsigned i = 0; i < clusters.size(); i++)
    {
      std::cout << "Cluster:";
      for(unsigned j = 0; j < clusters[i].size(); j++)
	std::cout << " " << clusters[i][j];
      std::cout << std::endl;
    }

  MSW_CC::Morse_coalescence_forest forest;
  MSW.build_Morse_coalescence_forest(forest);
  std::cout << "Number of vertices / edges in forest: " << boost::num_vertices(forest) << " / " << boost::num_edges(forest) << std::endl;
  
  std::ofstream out("forest.xml");
  boost::archive::xml_oarchive* xml_out = new boost::archive::xml_oarchive(out);
  *xml_out << boost::serialization::make_nvp("msw_cc", MSW);
  delete xml_out;
  out.close();
  
  MSW_CC MSW_2;
  std::ifstream in("forest.xml");
  boost::archive::xml_iarchive* xml_in = new boost::archive::xml_iarchive(in);
  *xml_in >> boost::serialization::make_nvp("msw_cc", MSW_2);
  delete xml_in;
  in.close();

  return 0;


}
