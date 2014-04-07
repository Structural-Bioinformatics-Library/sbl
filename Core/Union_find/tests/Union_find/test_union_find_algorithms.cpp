#include <iostream>
#include <cstdlib>
#include "ABS-core/CADS/Union_find.hpp"

typedef CADS::T_Union_find_contains<unsigned> Union_find;

struct Are_in_same_cc
{
  bool operator()(const Union_find::Vertex* u, const Union_find::Vertex* v)const
  {
    return (u->data() + v->data()) % 2 == 0;
  }
};

int main(int argv, char** argc)
{

  unsigned n = 100;
  if(argv > 1)
    n = atoi(argc[1]);

  Union_find uf;
  for(unsigned i = 0; i < n; i++)
    uf.make_set(i);

  std::cout << "Testing quadratic_union... ";
  uf.quadratic_union(Are_in_same_cc());
  assert(uf.get_number_of_vertices() < 2 || uf.get_number_of_independent_sets() == 2);
  std::cout << "passed." << std::endl;

  uf.reset();

  std::list<std::pair<Union_find::Vertex*, Union_find::Vertex*> > edges;
  for(unsigned i = 0; i < n - 2; i++)
    edges.push_back(std::make_pair(uf[i], uf[i+2]));

  std::cout << "Testing union_from_edges... ";
  uf.union_from_edges(edges.begin(), edges.end());
  assert(uf.get_number_of_vertices() < 2 || uf.get_number_of_independent_sets() == 2);
  std::cout << "passed." << std::endl;

}
