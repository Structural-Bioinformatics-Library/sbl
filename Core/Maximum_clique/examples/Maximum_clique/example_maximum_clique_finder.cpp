#include <fstream>
#include <iostream>
#include <boost/graph/adjacency_list.hpp>
#include <SBL/CADS/Maximum_clique_finder.hpp>

typedef boost::adjacency_list<boost::vecS, boost::vecS, boost::undirectedS> Graph;
typedef boost::graph_traits<Graph>::vertex_descriptor Vertex;
typedef SBL::CADS::T_Maximum_clique_finder<Graph> Finder;

/*
 * from file data/graph_edges.txt:
 * this creates the following graph, and test max clique on it
 *
 *  (0)       (1)
 *     \     / | \
 *      \   /  |  \
 *       (2)---|---(3)
 *      /   \  |  /
 *     /     \ | /
 *  (4)-------(5)
 *
 *  -> Maximum clique should be {1,2,3,5}
 */

int main(int argv, char* argc[])
{

  if(argv < 2) return -1;

  Graph G;
  std::vector<Vertex> vertices;
  std::ifstream in(argc[1]);
  while(!in.eof())
    {
      unsigned i, j;
      in >> i; if(in.eof()) continue; 
      in >> j; if(in.eof()) continue; 
      while(boost::num_vertices(G) <= std::max(i, j))
	vertices.push_back(boost::add_vertex(G));
      boost::add_edge(vertices[i], vertices[j], G);
    }
  in.close();

  Finder finder;
  std::vector<Vertex> clique;
  finder(G, std::back_inserter(clique));

  std::cout <<  "Maximum clique has " << clique.size() << " vertices: {";
  for(unsigned i = 0; i< clique.size() -1; i++)
    std::cout << clique[i] << ",";
  std::cout << clique[clique.size()-1] << "}" << std::endl;
}

