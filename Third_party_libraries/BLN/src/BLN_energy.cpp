#include <BLN/BLN_energy_evaluator.hpp>
#include <CGAL/Cartesian_d.h>
#include <fstream>
#include <iostream>

typedef double                FT;
typedef CGAL::Cartesian_d<FT> K;

//Take a file listing conformations as Point_d, and print their energies on screen
int main(int argv, char* argc[])
{

  if(argv < 1)
    return 0;

  std::cout.precision(20);

  if(argv > 2)
    std::cout.precision(atoi(argc[2]));

  T_BLN_energy_evaluator<FT> get_energy;

  std::ifstream in(argc[1]); 
  while(!in.eof())
    {
      K::Point_d p;
      in >> p;
      if(in.eof())
	continue;
      std::cout << get_energy(p) << std::endl;
    }
  in.close();
  return 0;
}
