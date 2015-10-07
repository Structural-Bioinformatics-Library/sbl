//! \sbl_add_program_to_Applications{sbl-Morse-theory-based-analyzer-nng-angular-density-neighbors.exe, Computes the watershed transform of an ensemble of d-dimensional points embedded in a NNG\, with an angular distance between the points\, and a height corresponding to a local density, Morse_Smale_Witten_chain_complex}

#include <SBL/CSB/Squared_angular_internal_distance.hpp>
#include <CGAL/Cartesian_d.h>

#include "Morse_theory_based_analyzer_for_conformations_traits.hpp"
#include "Morse_theory_based_analyzer_for_conformations_workflow.hpp"

#include "Morse_functions.hpp"

typedef CGAL::Cartesian_d<double>                                     K;

namespace boost
{
  namespace serialization
  {
    template <class Archive>
    void serialize(Archive& ar, typename K::Point_d& p, boost::serialization::version_type flags)
    {
      std::list<K::FT> coords(p.cartesian_begin(), p.cartesian_end());
      ar & boost::serialization::make_nvp("coordinates", coords);
      p = typename K::Point_d(coords.size(), coords.begin(), coords.end());
    }
  }
}
typedef SBL::CSB::T_Angular_internal_distance<K::Point_d> Distance;

template <class Graph>
class T_Morse_function : public T_Morse_function_for_NNG_density_from_neighbors<Graph, K::FT, true>{};

typedef T_Morse_theory_based_analyzer_for_conformations_traits<K, Distance, T_Morse_function>  Traits;
typedef T_Morse_theory_based_analyzer_for_conformations_workflow<Traits>                       Workflow;

int main(int argc, char *argv[])
{
  Workflow workflow("sbl-Morse-theory-based-analyzer-nng-angular-density-neighbors", "This application is designed for angular internal distances with density functions related to the number of neighbors.");
  workflow.start(argc, argv);
  return 0;
}

