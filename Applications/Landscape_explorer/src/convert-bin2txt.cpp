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
  boost::archive::text_oarchive* text = new boost::archive::text_oarchive(out);

  Archive_converter conv;

  conv.convert<std::list<EL_sample> >(*bin, *text);

  delete bin;
  delete text;

  in.close();
  out.close();

}
