#include <SBL/GT/Morse_Smale_Witten_chain_complex.hpp>
#include <SBL/GT/Morse_theory_based_analyzer.hpp>
#include <boost/graph/adjacency_list.hpp>
#include <SBL/IO/Disconnectivity_forest_embedder.hpp>
#include <SBL/IO/Disconnectivity_forest_drawer_eps.hpp>
#include<fstream>
#include<iostream>

typedef boost::adjacency_list<boost::vecS, boost::vecS, boost::undirectedS, double, double>  Graph;


class Morse_function
{
public:
  typedef double                                        FT;
  typedef boost::graph_traits<Graph>::vertex_descriptor Point;
  const Graph* m_G;
  Morse_function(const Graph* G = NULL): m_G(G){}
  const FT& operator()(const Point& p)const
  {
    return (*this->m_G)[p];
  }
};

typedef SBL::GT::T_Morse_Smale_Witten_chain_complex<Morse_function> MSW_CC;
typedef SBL::GT::T_Morse_theory_based_analyzer<MSW_CC>              MTB_analyzer;
typedef MTB_analyzer::Disconnectivity_forest                        Disconnectivity_forest;

int main(int argc, char *argv[]){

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

  std::vector<boost::graph_traits<Graph>::vertex_descriptor> vertices;
  vertices.push_back(boost::add_vertex(4, G));
  vertices.push_back(boost::add_vertex(6, G));
  vertices.push_back(boost::add_vertex(4, G));
  vertices.push_back(boost::add_vertex(5, G));
  vertices.push_back(boost::add_vertex(1, G));
  vertices.push_back(boost::add_vertex(4, G));
  vertices.push_back(boost::add_vertex(3, G));
  vertices.push_back(boost::add_vertex(5, G));
  vertices.push_back(boost::add_vertex(0, G));
  for(unsigned i = 1; i < vertices.size(); i++)
    boost::add_edge(vertices[i-1], vertices[i], G);

  Morse_function function(&G);
  MSW_CC msw(function);
  std::vector<MSW_CC::Critical_vertex> critical_vertices;
  for(unsigned i = 0; i < vertices.size(); i++)
    critical_vertices.push_back(msw.add_critical_vertex(vertices[i], i % 2));
  msw.connect_critical_vertices(critical_vertices[1], critical_vertices[0]);
  msw.connect_critical_vertices(critical_vertices[1], critical_vertices[2]);
  msw.connect_critical_vertices(critical_vertices[3], critical_vertices[2]);
  msw.connect_critical_vertices(critical_vertices[3], critical_vertices[4]);
  msw.connect_critical_vertices(critical_vertices[5], critical_vertices[4]);
  msw.connect_critical_vertices(critical_vertices[5], critical_vertices[6]);
  msw.connect_critical_vertices(critical_vertices[7], critical_vertices[6]);
  msw.connect_critical_vertices(critical_vertices[7], critical_vertices[8]);

  MTB_analyzer analyzer(msw);

  std::cout << "Number of critical vertices: " << msw.get_number_of_critical_vertices() << std::endl;
  std::cout << "Number of minima: " << msw.get_number_of_critical_vertices(0) << std::endl;
  std::cout << "Number of 1-saddles: " << msw.get_number_of_critical_vertices(1) << std::endl;

  if(argc > 1)
    {
      analyzer.simplify(atoi(argv[1]));

      std::cout << "After persistence: " << std::endl;

      std::cout << "Number of critical vertices: " << msw.get_number_of_critical_vertices() << std::endl;
      std::cout << "Number of minima: " << msw.get_number_of_critical_vertices(0) << std::endl;
      std::cout << "Number of 1-saddles: " << msw.get_number_of_critical_vertices(1) << std::endl;
    }


  std::ofstream out("disconnectivity_forest.eps");
  SBL::IO::T_Disconnectivity_forest_embedder<Disconnectivity_forest, MSW_CC> 
    embedder(analyzer.get_disconnectivity_forest(), msw);
  SBL::IO::T_Disconnectivity_forest_drawer_eps<Disconnectivity_forest, 
					       SBL::IO::T_Disconnectivity_forest_embedder<Disconnectivity_forest, 
											  MSW_CC> >
    drawer(embedder, out);
  for(typename boost::graph_traits<Disconnectivity_forest>::edge_iterator
	it = boost::edges(analyzer.get_disconnectivity_forest()).first; it != boost::edges(analyzer.get_disconnectivity_forest()).second; it++)
    drawer(boost::source(*it, analyzer.get_disconnectivity_forest()), boost::target(*it, analyzer.get_disconnectivity_forest()), 
	   analyzer.get_disconnectivity_forest());
  
  out.close();
  
  std::string cmd = "ps2pdf disconnectivity_forest.eps; xpdf disconnectivity_forest.pdf&" ;
  std::system(cmd.c_str());
  
  return 0;
}
