#include <iostream>
#include "IG_label_traits.hpp"
#include "CSB/System_label_forest.hpp"

using namespace CSB;
typedef IG_label_traits<>                                 Partner_label_traits;
typedef T_System_label_forest<Partner_label_traits>       Partner_label_forest;

int main(int argc, char *argv[])
{

  Partner_label_forest forest;
  std::cout << forest << std::endl;

  return 0;
}

