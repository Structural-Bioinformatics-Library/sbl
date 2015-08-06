#include <SBL/CADS/Union_find.hpp>
#include <algorithm>
#include <iostream>
#include <fstream>
#include <cstdlib>

typedef SBL::CADS::Union_find_default Union_find;

int main(int argv, char** argc)
{
  unsigned n = 10;
  if(argv > 1)
    n = atoi(argc[1]);

  Union_find uf;

  for(unsigned i = 0; i < n; i++)
    uf.make_set();

  std::cout << "Testing size of Union-Find structure... ";
  assert(uf.get_number_of_vertices() == n);
  std::cout << "passed." << std::endl;

  std::cout << "Testing reset of Union-Find structure... ";
  uf.reset();
  std::cout << "passed." << std::endl;

  std::cout << "Testing clear of Union-Find structure... ";
  uf.clear();
  std::cout << "passed." << std::endl;


}
