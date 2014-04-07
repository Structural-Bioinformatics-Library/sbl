#include <iostream>
#include <cstdlib>
#include "ABS-core/CADS/Union_find.hpp"

typedef CADS::Union_find_default Union_find;

int main(int argv, char** argc)
{
  unsigned n = 10;
  if(argv > 1)
    n = atoi(argc[1]);

  Union_find uf;

  std::cout << "Testing empty Union-Find structure... ";
  assert(uf.is_empty());
  std::cout << "passed." << std::endl;

  for(unsigned i = 0; i < n; i++)
    uf.make_set();

  std::cout << "Testing size of Union-Find structure... ";
  assert(uf.get_number_of_vertices() == n);
  std::cout << "passed." << std::endl;

  std::cout << "Testing singletons...";
  for(unsigned i = 0; i < uf.get_number_of_vertices(); i++)
    assert(uf.is_singleton(uf[i]));
  std::cout << "passed." << std::endl;

  std::cout << "Testing leader state of vertices...";
  for(unsigned i = 0; i < uf.get_number_of_vertices(); i++)
    assert(uf.is_leader(uf[i]));
  std::cout << "passed." << std::endl;

  std::cout << "Testing singleton state of vertices...";
  for(unsigned i = 0; i < uf.get_number_of_vertices(); i++)
    assert(uf.is_singleton(uf[i]));
  std::cout << "passed." << std::endl;


}
