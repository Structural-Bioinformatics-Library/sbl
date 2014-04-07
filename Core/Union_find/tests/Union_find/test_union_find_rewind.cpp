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

  std::cout << "Testing rewind_before_union... ";
  if(50 < uf.get_number_of_vertices())
    uf.rewind_before_union_sets(uf[50], uf[52]);
  assert(uf.find_set(uf[50]) != uf.find_set(uf[52]));
  std::cout << "passed." << std::endl;

  for(unsigned i = 0; i < n; i++)
    uf.make_set();

  std::cout << "Testing rewind_before_insertion... ";
  if(50 < uf.get_number_of_vertices())
    uf.rewind_before_make_set(uf[50]);
  assert(uf.get_number_of_vertices() <= 50);
  std::cout << "passed." << std::endl;

}
