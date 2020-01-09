#include <CGAL/Gmpfr.h>
#include <CGAL/Gmpfi.h>
#include <CGAL/Interval_nt.h>
#include <CGAL/Interval_arithmetic.h>
#include <CGAL/Interval_arithmetic_impl.h>

namespace SBL
{

  namespace GT
  {

  class Real_value_kernel_for_frechet_mean;
  template<class K>
  class Interval_smaller_than;
  template<class K>
  class Sign_of_derivative;
  class Real_value_kernel_for_frechet_mean
  {
      public:
    typedef Real_value_kernel_for_frechet_mean self;
    typedef double FT;
    typedef CGAL::Uncertain<bool> Uncertain;
    //typedef Sign_of_derivative<self> SD;
    //typedef Interval_smaller_than<self> IST;
      void set_static_double(double c){cap=c;}
  public:
      static double cap;
  };
  template<class K>
  class Interval_smaller_than{
      Interval_smaller_than(){}
      bool operator ()(typename K::FT Interval1,typename K::FT Interval2){return (Interval2-Interval1)<K::cap;}
  };
  template<class K>
  class Sign_of_derivative{
      Sign_of_derivative(){}
      typename K::Uncertain operator ()(typename K::FT derivative){return derivative<0;}
  };
  }
}
