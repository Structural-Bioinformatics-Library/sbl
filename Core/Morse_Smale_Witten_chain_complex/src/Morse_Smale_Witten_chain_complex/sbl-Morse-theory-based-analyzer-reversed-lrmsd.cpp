//! \addExecutableToApplications{sbl-watershed-transform.exe, Computes the watershed transform of an ensemble of d-dimensional points with a given weight, Morse_Smale_Witten_chain_complex}

#include <CGAL/Cartesian_d.h>
#include <SBL/CSB/Least_RMSD_cartesian.hpp>

#include "Morse_Smale_Witten_chain_complex_traits.hpp"
#include "Morse_Smale_Witten_chain_complex_workflow.hpp"

typedef CGAL::Cartesian_d<double>                                     K;

namespace boost
{
  namespace serialization
  {
    template <class Archive>
    void serialize(Archive& ar, typename K::Point_d& p, boost::serialization::version_type flags)
    {
      std::list<K::FT> coords(p.cartesian_begin(), p.cartesian_end());
      unsigned dim = p.dimension();
      ar & boost::serialization::make_nvp("dimension", dim);
      ar & boost::serialization::make_nvp("coordinates", coords);
      p = typename K::Point_d(dim, coords.begin(), coords.end());
    }
  }
}


typedef SBL::CSB::T_Least_RMSD_cartesian<K::Point_d>                  Distance;

typedef T_Morse_Smale_Witten_chain_complex_traits<K, Distance>  Traits;
typedef T_Morse_Smale_Witten_chain_complex_workflow<Traits, true>  Workflow;

int main(int argc, char *argv[])
{

  Workflow workflow("sbl-Morse-theory-based-analyzer-lrmsd", "This application is designed for lRMSD distance.");
  workflow.start(argc, argv);
  return 0;
}

