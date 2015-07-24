#include <SBL/GT/Morse_Smale_Witten_chain_complex.hpp>
#include <SBL/GT/Morse_theory_based_analyzer.hpp>
#include <SBL/IO/Disconnectivity_forest_embedder.hpp>
#include <SBL/IO/Disconnectivity_forest_drawer_eps.hpp>
#include<fstream>
#include<iostream>

class Morse_function
{
public:
  typedef int       FT;
  typedef int       Point;
  const FT& operator()(const Point& p)const
  {
    return p;
  }
};

typedef SBL::GT::T_Morse_Smale_Witten_chain_complex<Morse_function> MSW_CC;
typedef SBL::GT::T_Morse_theory_based_analyzer<MSW_CC>              MTB_analyzer;
typedef MTB_analyzer::Disconnectivity_forest                        Disconnectivity_forest;

int main(int argc, char *argv[]){

  MSW_CC msw;
  std::vector<MSW_CC::Critical_vertex> critical_vertices;
  critical_vertices.push_back(msw.add_critical_vertex(0, 0));
  critical_vertices.push_back(msw.add_critical_vertex(1, 0));
  critical_vertices.push_back(msw.add_critical_vertex(2, 0));
  critical_vertices.push_back(msw.add_critical_vertex(3, 0));
  critical_vertices.push_back(msw.add_critical_vertex(4, 1));
  critical_vertices.push_back(msw.add_critical_vertex(5, 1));
  critical_vertices.push_back(msw.add_critical_vertex(6, 1));
  critical_vertices.push_back(msw.add_critical_vertex(7, 1));
  critical_vertices.push_back(msw.add_critical_vertex(8, 1));
  critical_vertices.push_back(msw.add_critical_vertex(9, 1));
  critical_vertices.push_back(msw.add_critical_vertex(10, 2));
  critical_vertices.push_back(msw.add_critical_vertex(11, 2));
  critical_vertices.push_back(msw.add_critical_vertex(12, 2));
  critical_vertices.push_back(msw.add_critical_vertex(13, 2));
  critical_vertices.push_back(msw.add_critical_vertex(14, 3));

  msw.connect_critical_vertices(critical_vertices[4], critical_vertices[0]);
  msw.connect_critical_vertices(critical_vertices[4], critical_vertices[1]);
  msw.connect_critical_vertices(critical_vertices[5], critical_vertices[0]);
  msw.connect_critical_vertices(critical_vertices[5], critical_vertices[2]);
  msw.connect_critical_vertices(critical_vertices[6], critical_vertices[0]);
  msw.connect_critical_vertices(critical_vertices[6], critical_vertices[3]);
  msw.connect_critical_vertices(critical_vertices[7], critical_vertices[1]);
  msw.connect_critical_vertices(critical_vertices[7], critical_vertices[2]);
  msw.connect_critical_vertices(critical_vertices[8], critical_vertices[1]);
  msw.connect_critical_vertices(critical_vertices[8], critical_vertices[3]);
  msw.connect_critical_vertices(critical_vertices[9], critical_vertices[2]);
  msw.connect_critical_vertices(critical_vertices[9], critical_vertices[3]);

  msw.connect_critical_vertices(critical_vertices[13], critical_vertices[4]);
  msw.connect_critical_vertices(critical_vertices[13], critical_vertices[5]);
  msw.connect_critical_vertices(critical_vertices[13], critical_vertices[6]);
  msw.connect_critical_vertices(critical_vertices[10], critical_vertices[4]);
  msw.connect_critical_vertices(critical_vertices[10], critical_vertices[7]);
  msw.connect_critical_vertices(critical_vertices[10], critical_vertices[8]);
  msw.connect_critical_vertices(critical_vertices[11], critical_vertices[5]);
  msw.connect_critical_vertices(critical_vertices[11], critical_vertices[8]);
  msw.connect_critical_vertices(critical_vertices[11], critical_vertices[9]);
  msw.connect_critical_vertices(critical_vertices[12], critical_vertices[6]);
  msw.connect_critical_vertices(critical_vertices[12], critical_vertices[7]);
  msw.connect_critical_vertices(critical_vertices[12], critical_vertices[9]);

  msw.connect_critical_vertices(critical_vertices[14], critical_vertices[10]);
  msw.connect_critical_vertices(critical_vertices[14], critical_vertices[11]);
  msw.connect_critical_vertices(critical_vertices[14], critical_vertices[12]);
  msw.connect_critical_vertices(critical_vertices[14], critical_vertices[13]);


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
