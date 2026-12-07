#include <SBL/CADS/Union_find.hpp>
#include <algorithm>
#include <iostream>
#include <fstream>
#include <cstdlib>

typedef SBL::CADS::Union_find_default Union_find;

int main(int argv, char** argc)
{
  if(argv < 2) return -1;

  Union_find uf;

  std::ifstream in(argc[1]);
  //Store all edges from the file. 
  while(!in.eof()){
    unsigned u, v; 
    in >> u;
    if(in.eof()) continue;
    in >> v;
    if(in.eof()) continue;
    while(uf.get_number_of_vertices() <= std::max(u, v))
      uf.make_set();
    uf.union_sets(uf[u], uf[v]);
  }

  std::cout << "Testing rewind_before_union... ";
  uf.rewind_before_union_sets(uf[0], uf[uf.get_number_of_vertices() - 1]);
  assert(uf.find_set(uf[0]) != uf.find_set(uf[uf.get_number_of_vertices() - 1]));
  std::cout << "passed." << std::endl;

}
