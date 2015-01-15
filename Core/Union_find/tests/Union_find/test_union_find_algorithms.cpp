#include <SBL/CADS/Union_find.hpp>
#include <algorithm>
#include <iostream>
#include <fstream>
#include <cstdlib>

typedef SBL::CADS::T_Union_find_contains<unsigned> Union_find;
typedef Union_find::Vertex                         Vertex;
typedef std::pair<Vertex*, Vertex*>                Edge;

class Are_in_same_cc
{
public:
  bool operator()(const Union_find::Vertex* u, const Union_find::Vertex* v)const
  {
    return (u->data() + v->data()) % 2 == 0;
  }
};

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

  std::cout << "Testing quadratic_union... ";
  uf.quadratic_union(Are_in_same_cc());
  assert(uf.get_number_of_vertices() < 2 || uf.get_number_of_independent_sets() == 2);
  std::cout << "passed." << std::endl;

  uf.reset();

  std::cout << "Testing union_from_edges... ";
  uf.union_from_edges(edges.begin(), edges.end());
  assert(uf.get_number_of_vertices() < 2 || uf.get_number_of_independent_sets() == 2);
  std::cout << "passed." << std::endl;

}
