#include <CGAL/Cartesian_d.h>

#include <iostream>
#include <fstream>
#include <SBL/IO/Archive_converter.hpp>

#include <SBL/Models/BLN_conformation.hpp>
#include <SBL/Models/Elevated_sample.hpp>
#include <SBL/Models/Sample_manipulators.hpp>

typedef double NT;
//typedef CGAL::Interval_nt<> NT;
typedef CGAL::Cartesian_d<NT>             Kernel_d; 
typedef T_BLN_conformation<Kernel_d>      Sample_rep; 
typedef SBL::Models::T_Elevated_sample<Sample_rep>           EL_sample;

int main(int argv, char** argc)
{

  if(argv < 3)
    return 0;

  std::ifstream in(argc[1]);
  std::list<EL_sample*> samples;
  typedef SBL::IO::T_Hierarchical_serialization_xml_iarchive<EL_sample, boost::archive::binary_iarchive> Input_archive;
  Input_archive::get_data(in, std::back_inserter(samples));
  in.close();

  std::ofstream out(argc[2]);
  unsigned i = 0;
  for(std::list<EL_sample*>::const_iterator it = samples.begin(); it != samples.end(); it++, i++)
    {
      out << (**it).dimension();
      for(unsigned i = 0; i < (**it).dimension(); i++)
	{
	  double d = CGAL::to_double((**it)[i]);
	  out << " " << d;
	  std::cout<<" "<<d;
	}
      out << std::endl;
    }

  out.close();

}
