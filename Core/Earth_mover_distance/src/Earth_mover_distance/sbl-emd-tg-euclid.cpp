//! \sbl_add_program_to_Core{sbl-emd-tg-euclid.exe, Earth Mover Distance solver for transition graphs using Euclidean metric, Earth_mover_distance}

#include "EMD_traits_transition_graph.hpp"
#include "EMD_workflow.hpp"
#include <CGAL/Cartesian_d.h>


typedef CGAL::Cartesian_d<double>             Kernel_dD; 
typedef Kernel_dD::Point_d                    Point_dD;
typedef Kernel_dD::Squared_distance_d         Squared_distance_dD;

namespace boost{
  namespace serialization{
    template <class Archive> 
    void serialize(Archive& ar, typename Kernel_dD::Point_d& p, boost::serialization::version_type flags){

      std::list<typename Kernel_dD::FT> coords(p.cartesian_begin(), p.cartesian_end());
      ar & boost::serialization::make_nvp("coordinates", coords);
      p = typename Kernel_dD::Point_d(coords.size(), coords.begin(), coords.end());
    }
  }
}

class EMD_distance
{
public:
  typedef Kernel_dD::Point_d    Point; 
  typedef Kernel_dD::FT         FT;
  inline double operator()(const Point& a, const Point& b)const
  {
    Squared_distance_dD dist;
    return CGAL::sqrt( dist(a,b) );
  }
};

typedef T_EMD_traits_transition_graph<Kernel_dD, EMD_distance> Traits;
typedef T_EMD_workflow<Traits>                                 Workflow;

int main(int argc, char *argv[])
{
  Workflow workflow("sbl-emd-rf-euclid", "This application is designed for transition graphs in Euclidean space.");
  workflow.start(argc, argv);
  return 0;
}
