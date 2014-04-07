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

  for(unsigned i = 0; i < uf.get_number_of_vertices(); i++)
    if(i + 2 < uf.get_number_of_vertices())
      uf.union_sets(uf[i], uf[i+2]);
 
  std::cout << "Testing size of independent sets... " << std::endl;
  unsigned k = 0;
  for(Union_find::Leaders_iterator it = uf.leaders_begin(); it != uf.leaders_end(); it++)
    k += std::distance(uf.independent_set_begin(*it), uf.independent_set_end(*it));
  assert(k == uf.get_number_of_vertices());
  std::cout << "passed." << std::endl;
  
}
