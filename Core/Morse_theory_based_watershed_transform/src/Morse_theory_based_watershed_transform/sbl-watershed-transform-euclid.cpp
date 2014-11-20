//! \addExecutableToApplications{sbl-watershed-transform.exe, Computes the watershed transform of an ensemble of d-dimensional points with a given weight, Morse_theory_based_watershed_transform}

#include <CGAL/Cartesian_d.h>
#include <CGAL/Gmpq.h>
#include <SBL/CSB/Least_RMSD_cartesian.hpp>

#include "Morse_theory_based_watershed_transform_traits.hpp"

typedef CGAL::Cartesian_d<double>                                     K;
//typedef CGAL::Cartesian_d<CGAL::Gmpq>                                 K;

namespace boost
{
  namespace serialization
  {
    template <class Archive>
    void serialize(Archive& ar, K::FT& q, boost::serialization::version_type flags)
    {
      double d = CGAL::to_double(q);
      ar & boost::serialization::make_nvp("value", d);
      q = d;
    }
    template <class Archive>
    void serialize(Archive& ar, typename K::Point_d& p, boost::serialization::version_type flags)
    {
      std::list<typename K::FT> coords(p.cartesian_begin(), p.cartesian_end());
      unsigned dim = p.dimension();
      ar & boost::serialization::make_nvp("dimension", dim);
      ar & boost::serialization::make_nvp("coordinates", coords);
      p = typename K::Point_d(dim, coords.begin(), coords.end());
    }
  }
}


struct Distance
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

typedef T_Morse_theory_based_watershed_transform_traits<K, Distance>  Traits;

namespace std
{
  ostream& operator<<(ostream& out, const Traits::Elevated_point& p)
  {
    out << p.first << std::endl;
  }
}

#include "Morse_theory_based_watershed_transform_manager.hpp"

int main(int argc, char *argv[])
{
  Morse_theory_based_watershed_transform_manager manager;
  manager.parse_command_line(argc, argv);
  manager.run_application();
  return 0;
}

