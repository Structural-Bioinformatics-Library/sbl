//Output
#include <iostream>

//CGAL simple triangulation
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Triangulation_3.h>
typedef CGAL::Exact_predicates_inexact_constructions_kernel EPICK;
typedef CGAL::Triangulation_3<EPICK>                        Triangulation_3;

#include "GT/Triangulation_toolbox.hpp"
using namespace GT;

typedef T_Triangulation_toolbox<Triangulation_3>            Triangulation_toolbox;

int main(int argc, char *argv[])
{
  //todo

  return 0;
}
