//! \sbl_add_program_to_Applications{sbl-cenergy-landscape-analysis-euclid.exe, Analyse the transition graph of an elevated sampled energy landscape using Euclidean distance metric , Energy_landscape_analysis}

#include "Energy_landscape_analysis_traits.hpp"
#include "Energy_landscape_analysis_workflow.hpp"

#include <CGAL/Cartesian_d.h>

#include <SBL/Models/Elevated_sample.hpp>

typedef CGAL::Cartesian_d<double>                                                K;


typedef SBL::Models::T_Elevated_sample<SBL::Models::T_Sample_as_point_d<K::FT> > EL_sample;
class Distance
{
public:
  typedef EL_sample Point;
  typedef K::FT     FT;
  inline FT operator()(const Point& p, const Point& q)const{return CGAL::sqrt((p - q).squared_length());}
};

typedef T_Energy_landscape_analysis_traits<K, EL_sample, Distance>               Traits;
typedef T_Energy_landscape_analysis_workflow<Traits>                             Workflow;


int main(int argc, char *argv[])
{
  Workflow workflow("sbl-energy-landscape-analysis-euclid", "");
  workflow.start(argc, argv);
  return 0;
}
