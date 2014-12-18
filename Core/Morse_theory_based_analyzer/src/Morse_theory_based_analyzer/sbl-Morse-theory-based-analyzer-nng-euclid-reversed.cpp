//! \addExecutableToApplications{sbl-Morse-theory-based-analyzer-nng-euclid-reversed.exe, Computes the watershed transform of an ensemble of d-dimensional points with a given weight, Morse_Smale_Witten_chain_complex}

#include <CGAL/Cartesian_d.h>
#include <SBL/CSB/Least_RMSD_cartesian.hpp>

#include "Morse_theory_based_analyzer_for_NNG_traits.hpp"
#include "Morse_theory_based_analyzer_for_NNG_workflow.hpp"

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

class Distance
{
public:
  typedef K::FT      FT;
  typedef K::Point_d Point;
private:
  static K::Squared_distance_d s_dist; //it's a functor, then I need an instance object
public:
  inline FT operator()(const Point& p, const Point& q)const{return s_dist(p, q);}
};

K::Squared_distance_d Distance::s_dist;

template <class Graph>
class T_Morse_function : public T_Morse_function_for_NNG_density_from_distance_to_neighbors<Graph, K::FT, true>{};

typedef T_Morse_theory_based_analyzer_for_NNG_traits<K, Distance, T_Morse_function>   Traits;
typedef T_Morse_theory_based_analyzer_for_NNG_workflow<Traits>                        Workflow;

int main(int argc, char *argv[])
{
  Workflow workflow("sbl-Morse-theory-based-analyzer-nng-euclid-reversed", "This application is designed for euclidean distance.");
  workflow.start(argc, argv);
  return 0;
}

