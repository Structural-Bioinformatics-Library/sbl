//! \addExecutableToApplications{sbl-watershed-transform.exe, Computes the watershed transform of an ensemble of d-dimensional points with a given weight, Morse_Smale_Witten_chain_complex}

#include <CGAL/Cartesian_d.h>
#include <SBL/CSB/Least_RMSD_cartesian.hpp>

#include "Morse_Smale_Witten_chain_complex_traits.hpp"
#include "Morse_Smale_Witten_chain_complex_workflow.hpp"

//todo: sens de l'arbre selon que MaximumTag = true or false

//todo: visualiser un nombre donne d'arbres plutot que la foret entiere

//todo: refaire le delta-height pour grouper les saddles distant de delta-height

//todo: Sublevelset_partition -> given by sublevelsets with tomato and Stable_manifold_partition -> given by coalescence_forest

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

typedef T_Morse_Smale_Witten_chain_complex_traits<K, Distance>  Traits;
typedef T_Morse_Smale_Witten_chain_complex_workflow<Traits, false> Workflow;

int main(int argc, char *argv[])
{
  Workflow workflow("sbl-MSW-chain-complex-euclid", "This application is designed for euclidean distance.");
  workflow.start(argc, argv);
  return 0;
}

