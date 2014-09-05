#include "BLN/BLN_toolbox.hpp"
#include <fstream>
#include <iostream>

//Take a file listing conformations as Point_d, and print their energies on screen
int main(int argv, char* argc[])
{

  if(argv < 1)
    return 0;

  std::cout.precision(20);

  if(argv > 1)
    std::cout.precision(atoi(argc[2]));

  BLN_toolbox toolbox;
  const double rk_r = 231.2;
  const double rk_theta = 20.0;

  std::ifstream in(argc[1]);
  while(!in.eof())
    {
      unsigned dim;
      in >> dim;
      if(in.eof())
	continue;
      assert(dim == 3*NATOMS);
      double q[3*NATOMS]; 
      for(unsigned i = 0; i < dim; i++)
	{
	  in >> q[i];
	  if(in.eof())
	    continue;
	}
  
      double radii[NATOMS][NATOMS];
      double dist_prev[NATOMS];
      double bond_angle[NATOMS], tor_angle[NATOMS], costor[NATOMS];

      //get the internal coordinates
      toolbox.get_int_coords(q, dist_prev, bond_angle, tor_angle, radii, costor);

      double energy;
      toolbox.get_energy(bond_angle, tor_angle, radii, costor, rk_r, rk_theta, energy);
      std::cout << energy << std::endl;
    }
  in.close();
  return 0;
}
