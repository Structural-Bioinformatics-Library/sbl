#include <iostream>
#include <fstream>
#include <cstdlib>
#include <SBL/CADS/Union_find.hpp>

typedef SBL::CADS::Union_find_default              Union_find;
typedef Union_find::Vertex                         Vertex;
typedef std::pair<Vertex*, Vertex*>                Edge;

int main(int argv, char** argc)
{
  if(argv < 2) return -1;

  Union_find uf;

  std::ifstream in(argc[1]);
  //Store all edges from the file. 
  std::vector<Edge> edges;
  while(!in.eof()){
    unsigned u, v; 
    in >> u;
    if(in.eof()) continue;
    in >> v;
    if(in.eof()) continue;
    while(uf.get_number_of_vertices() <= std::max(u, v))
      uf.make_set(uf.get_number_of_vertices());
    edges.push_back(Edge(uf[u], uf[v]));
  }

  std::cout << "Testing number of independent sets... ";
  assert(uf.get_number_of_independent_sets() == uf.get_number_of_vertices());
  std::cout << "passed." << std::endl;

  uf.union_from_edges(edges.begin(), edges.end()); 

  std::cout << "Testing number of independent sets... ";
  assert(std::distance(uf.leaders_begin(), uf.leaders_end()) == uf.get_number_of_independent_sets());
  std::cout << "passed." << std::endl;

  std::cout << "Testing size of independent sets... " << std::endl;
  unsigned k = 0;
  for(Union_find::Leaders_iterator it = uf.leaders_begin(); it != uf.leaders_end(); it++)
    k += uf.get_size_of_independent_set(*it);
  assert(k == uf.get_number_of_vertices());
  std::cout << "passed." << std::endl;
  
}
