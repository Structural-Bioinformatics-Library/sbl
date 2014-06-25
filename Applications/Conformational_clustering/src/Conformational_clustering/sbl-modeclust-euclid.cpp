//! \addExecutableToApplications{sbl-modeclust-euclid.exe, Persistence based clustering on a given set of molecular conformations using euclidean distance, Conformational_clustering}

#include "Conformational_clustering_manager.hpp"
#include "Conformational_clustering_density_functions.hpp"

#include<CGAL/Cartesian_d.h>

typedef CGAL::Cartesian_d<double>                            K;
typedef K::FT                                                FT;
typedef K::Point_d                                           Point_d;
typedef Point_d                                              Sample;

namespace boost { namespace serialization {

    template <class Archive>
    void serialize(Archive& ar, Sample& sample, boost::serialization::version_type flags)
    {
      std::list<FT> coords(sample.cartesian_begin(), sample.cartesian_end());
      ar & boost::serialization::make_nvp("coordinates", coords);
      sample = Sample(coords.size(), coords.begin(), coords.end());
    }
  }}

struct Distance_base
{
  typedef K::FT                 FT;
  typedef Sample                Point;
  typedef K::Squared_distance_d Squared_distance;
  FT operator()(const Sample& p, const Sample& q)const
  {
    return CGAL::sqrt(Squared_distance()(p, q));
  }
};

//  typedef T_Conformational_clustering_density_function_from_neighbors<K>      Elevating_function;

typedef T_Conformational_clustering_density_function_from_distance_to_neighbors<K>  Elevating_function;

//  typedef T_Conformational_clustering_density_function_from_gaussian<K>               Elevating_function;
  
typedef T_Conformational_clustering_traits<Sample, Distance_base, Elevating_function> Traits;
typedef T_Conformational_clustering_manager<Traits>                                   Manager;

int main(int argc, char *argv[])
{
  Manager manager("sbl-modeclust-euclid", 
		  "Input data are points in Euclidean space.\nThe modes are those of a density estimate derived from a nearest neighbor graph\ndefined over the points.");
 
  manager.parse_command_line(argc, argv);
  manager.run_application();

  return 0;
}
