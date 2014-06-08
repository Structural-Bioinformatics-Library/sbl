//Output
#include <iostream>
#include <fstream>

//CGAL alpha complex
#include <CGAL/Cartesian_d.h>

#include <SBL/CSB/Molecular_conformation.hpp>
#include <CGAL/Gmpq.h>
typedef CGAL::Cartesian_d<CGAL::Gmpq>             K;
//typedef CGAL::Cartesian_d<double>             K;
// typedef SBL::CSB::T_Molecular_conformation<K> Conformation;
typedef SBL::CSB::T_Molecular_conformation<K, CGAL::Interval_nt<> > Conformation;

int main(int argc, char *argv[])
{
  
  Conformation conf;
  if(argc > 1)
    {
      std::ifstream in(argv[1]);
      in >> conf;
      in.close();
    }

  conf.set_internal_mode();
  std::cout << "Internal coordinates:" << conf << std::endl;
  return 0;
}
