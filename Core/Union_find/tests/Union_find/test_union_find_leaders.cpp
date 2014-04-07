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
  for(unsigned i = 0; i < n; i++)
    uf.make_set();

  std::cout << "Testing number of independent sets... ";
  assert(uf.get_number_of_independent_sets() == uf.get_number_of_vertices());
  std::cout << "passed." << std::endl;

  for(unsigned i = 0; i < uf.get_number_of_vertices(); i++)
    if(i + 2 < uf.get_number_of_vertices())
      uf.union_sets(uf[i], uf[i+2]);
 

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
