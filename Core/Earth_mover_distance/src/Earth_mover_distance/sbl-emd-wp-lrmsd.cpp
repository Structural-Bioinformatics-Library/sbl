//! \sbl_add_program_to_Core{sbl-emd-wp-lrmsd.exe, Earth Mover Distance solver for weighted points using LRMSD metric, Earth_mover_distance}

#include <SBL/Models/Conformation_traits_point_d.hpp>
#include "EMD_traits_vector.hpp"
#include "EMD_workflow.hpp"
#include <CGAL/Cartesian_d.h>
#include <SBL/CSB/Least_RMSD_cartesian.hpp>


typedef CGAL::Cartesian_d<double>             Kernel_dD; 
typedef Kernel_dD::Point_d                    Point_dD;
typedef Kernel_dD::Squared_distance_d         Squared_distance_dD;
typedef SBL::CSB::T_Least_RMSD_cartesian_with_chirality<Point_dD>  Least_RMSD;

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
  typedef Point_dD                Point; 
  typedef Least_RMSD::FT          FT;
  inline FT operator()(const Point& p, const Point& q)const
  {
    return Least_RMSD()(p, q);
  }
};

typedef T_EMD_traits_vector<EMD_distance> Traits;
typedef T_EMD_workflow<Traits>            Workflow;

int main(int argc, char *argv[])
{
  Workflow workflow("sbl-emd-wp-lrmsd", "This application is designed for weighted points with LRMSD distance.");
  workflow.start(argc, argv);
  return 0;
}
