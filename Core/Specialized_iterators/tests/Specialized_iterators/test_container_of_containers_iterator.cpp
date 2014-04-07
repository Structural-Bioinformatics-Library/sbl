#include "ABS-core/CADS/Container_of_containers_iterator.hpp"
#include <set>
#include <vector>
#include <iostream>

typedef std::set<int>            Index_set;
typedef std::vector<Index_set>   Index_set_vector;
typedef CADS::T_Container_of_containers_const_iterator<Index_set_vector::const_iterator>  
Container_of_containers_const_iterator;

int main()
{

  Index_set_vector sets(3);
  sets[0].insert(0);
  sets[1].insert(1);
  sets[1].insert(2);
  sets[2].insert(3);
  sets[2].insert(4);
  sets[2].insert(5);

  int n = 
    std::distance(Container_of_containers_const_iterator(sets.begin(), sets.end()),
		  Container_of_containers_const_iterator(sets.end(), sets.end()));
  
  std::cout << "Iterate over " << n << " elements." << std::endl;

  return 0;
}
