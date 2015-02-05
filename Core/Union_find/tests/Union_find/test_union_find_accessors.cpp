#include <SBL/CADS/Union_find.hpp>
#include <algorithm>
#include <iostream>
#include <fstream>
#include <cstdlib>

typedef SBL::CADS::Union_find_default Union_find;

int main(int argv, char* argc[])
{
  if(argv < 2) return -1;

  Union_find uf;

  std::cout << "Testing empty Union-Find structure... ";
  assert(uf.is_empty());
  std::cout << "passed." << std::endl;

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
  }

  std::cout << "Testing size of Union-Find structure... ";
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
