#include <iostream>
#include <cstdlib>
#include "ABS-core/CADS/Union_find.hpp"

typedef CADS::Union_find_default Union_find;

int main(int argv, char** argc)
{

  unsigned n = 100;
  if(argv > 1)
    n = atoi(argc[1]);

  Union_find uf;
  
  std::cout << "Testing make_set...";
  for(unsigned i = 0; i < n; i++)
    uf.make_set();
  assert(uf.get_number_of_vertices() == n);
  std::cout << "passed." << std::endl;
  

  std::cout << "Testing union_set...";
  for(unsigned i = 0; i < uf.get_number_of_vertices(); i++)
    if(i + 2 < uf.get_number_of_vertices())
      uf.union_sets(uf[i], uf[i+2]);
  assert(uf.get_number_of_vertices() < 2 || uf.get_number_of_independent_sets() == 2);
  std::cout << "passed." << std::endl;

  std::cout << "Testing find_set...";
  assert(uf.get_number_of_vertices() < 2 || (uf.find_set(uf[0]) != uf.find_set(uf[1])));
  assert(uf.get_number_of_vertices() < 3 || (uf.find_set(uf[0]) == uf.find_set(uf[2])));
  std::cout << "passed." << std::endl;
    
}
