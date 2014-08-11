#include <SBL/IO/Archive_converter.hpp>
#include <SBL/Models/BLN_conformation.hpp>
#include <CGAL/Cartesian_d.h>
#include "Energy_landscape_sample.hpp"

//typedef double NT;
typedef CGAL::Interval_nt<> NT;
typedef CGAL::Cartesian_d<NT>             Kernel_d; 
typedef T_BLN_conformation<Kernel_d>      Sample_rep; 
typedef T_EL_sample<Sample_rep>*          EL_sample;

int main(int argv, char** argc)
{

  if(argv < 3)
    return 0;

  std::ifstream in(argc[1]);
  std::ofstream out(argc[2]);

  boost::archive::binary_iarchive* bin = new boost::archive::binary_iarchive(in);

  std::list<EL_sample> samples;
  *bin >> samples;

  for(std::list<EL_sample>::const_iterator it = samples.begin(); it!= samples.end(); it++)
    {
      out << (*it)->dimension();
      for(unsigned i = 0; i < (*it)->dimension(); i++)
	out << " " << CGAL::to_double((**it)[i]);
      out << std::endl;
    }

  delete bin;
  in.close();
  out.close();

}
