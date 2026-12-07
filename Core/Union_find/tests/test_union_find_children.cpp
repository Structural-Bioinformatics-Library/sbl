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
 
  std::cout << "Testing size of independent sets... " << std::endl;
  unsigned k = 0;
  for(Union_find::Leaders_iterator it = uf.leaders_begin(); it != uf.leaders_end(); it++)
    k += std::distance(uf.independent_set_begin(*it), uf.independent_set_end(*it));
  assert(k == uf.get_number_of_vertices());
  std::cout << "passed." << std::endl;
  
}
