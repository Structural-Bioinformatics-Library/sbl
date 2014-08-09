#include <iostream>
#include <fstream>

#include <SBL/CADS/Union_find.hpp>

//No data attached to a UF vertex
typedef SBL::CADS::Union_find_default                                            Union_find;
typedef Union_find::Vertex                                                  Vertex;
typedef std::pair<Vertex*, Vertex*>                                         Edge;

int main(int argc, char *argv[])
{
  Union_find UF; std::vector<Edge> edges; unsigned n;

  //Read a file containing:
  //1) n, the number of vertices in UF;
  //2) one edge per line linking two vertices represented by their
  //   index (i.e order of insertion in UF);
  if(argc < 2) return 0;
  std::ifstream in(argv[1]);

  //Insert n vertices in UF
  in >> n;
  for(unsigned i = 0; i < n; i++) UF.make_set();

  //Store all edges from the file. 
  while(!in.eof()){
    unsigned u, v; in >> u >> v;
    edges.push_back(Edge(UF[u], UF[v]));
  }

  in.close();

  //Link the vertices using Union-Find algorithm.
  UF.union_from_edges(edges.begin(), edges.end());  

  //Print statistics:
  std::cout << "Number of independent sets: " << UF.get_number_of_independent_sets() << std::endl;
  
  std::cout << "Size of independent sets:";
  for(Union_find::Leaders_iterator it = UF.leaders_begin(); it != UF.leaders_end(); it++)
    std::cout << UF.get_size_of_independent_set(*it)
	      << " ";
  std::cout << std::endl;

  UF.clear();

  return 0;
}
