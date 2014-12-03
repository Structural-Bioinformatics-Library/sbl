#include <SBL/GT/Morse_theory_based_watershed_transform_2.hpp>
#include <SBL/GT/Morse_Smale_Witten_chain_complex.hpp>
#include <boost/graph/adjacency_list.hpp>
#include <iostream>

typedef int Vertex;

struct Get_height
{
  typedef int    FT;
  typedef Vertex Point;
  int operator()(Vertex u)const
  {
    return u;
  }
};

typedef SBL::GT::T_Morse_Smale_Witten_chain_complex<Get_height> MSW_CC;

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

  MSW_CC MSW;

  MSW_CC::Critical_vertex u_0 = MSW.add_critical_vertex(4, 0);
  MSW_CC::Critical_vertex u_1 = MSW.add_critical_vertex(6, 1);
  MSW_CC::Critical_vertex u_2 = MSW.add_critical_vertex(4, 0);
  MSW_CC::Critical_vertex u_3 = MSW.add_critical_vertex(5, 1);
  MSW_CC::Critical_vertex u_4 = MSW.add_critical_vertex(1, 0);
  MSW_CC::Critical_vertex u_5 = MSW.add_critical_vertex(4, 1);
  MSW_CC::Critical_vertex u_6 = MSW.add_critical_vertex(3, 0);
  MSW_CC::Critical_vertex u_7 = MSW.add_critical_vertex(5, 1);
  MSW_CC::Critical_vertex u_8 = MSW.add_critical_vertex(0, 0);

  MSW.connect_critical_vertices(u_1, u_0);
  MSW.connect_critical_vertices(u_1, u_2);
  MSW.connect_critical_vertices(u_3, u_2);
  MSW.connect_critical_vertices(u_3, u_4);
  MSW.connect_critical_vertices(u_5, u_4);
  MSW.connect_critical_vertices(u_5, u_6);
  MSW.connect_critical_vertices(u_7, u_6);
  MSW.connect_critical_vertices(u_7, u_8);

  MSW.cancel_pairs(n);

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

  return 0;


}
