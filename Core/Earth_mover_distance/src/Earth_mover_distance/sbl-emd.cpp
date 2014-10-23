#include <SBL/Modules/Module_manager_base.hpp>
#include "Transition_graph_loader.hpp"
#include <CGAL/Cartesian_d.h>
#include "Earth_mover_distance_vertex_info.hpp"
#include <SBL/CSB/Transition_graph_traits_standard.hpp>
#include <SBL/CSB/Transition_graph_traits_compressed.hpp>
#include <SBL/IO/Transition_graph_serialize.hpp>
#include <SBL/Modules/Earth_mover_distance_module.hpp>
#include <boost/archive/xml_iarchive.hpp>

struct Energy_landscape_comparison_traits
{
  typedef CGAL::Cartesian_d<double>                                        Kernel_dD; 
  typedef CGAL::Cartesian_d<double>::Point_d                               Point_dD;
  typedef SBL::CSB::T_Transition_graph_traits_compressed<Point_dD, double> Transition_graph_traits;

  typedef Kernel_dD::Squared_distance_d                                    Squared_distance_dD;
  struct EMD_distance_base
  {
    typedef Point_dD         Point; 
    typedef Kernel_dD::FT    Distance_number_type;
    typedef  Kernel_dD::FT   FT;
    inline double operator()(Point_dD a, Point_dD b) {
      Squared_distance_dD dist;
      return CGAL::sqrt( dist(a,b) );
    }
  };

  typedef typename Transition_graph_traits::Graph                          EMD_graph;

  typedef T_EMD_vertex_info<Transition_graph_traits>                       EMD_vertex_info_accessor;

};//end Energy_landscape_comparison_traits

namespace boost{
  namespace serialization{
    template <class Archive> 
    void serialize(Archive& ar, Energy_landscape_comparison_traits::Point_dD& p, boost::serialization::version_type flags){

      std::list<double> coords(p.cartesian_begin(), p.cartesian_end());
      ar & boost::serialization::make_nvp("coords", coords);
      p = Energy_landscape_comparison_traits::Point_dD(coords.size(), coords.begin(), coords.end());
    }
  }
}
typedef SBL::Models::T_Transition_graph_loader
<boost::archive::xml_iarchive,
 Energy_landscape_comparison_traits::Transition_graph_traits>  Transition_graph_loader;

class EMD_input : public SBL::Modules::Module_input
{

public:
  Transition_graph_loader* m_loader;
  
  inline EMD_input(Transition_graph_loader* loader)
    : m_loader(loader)
  {
  }

  inline Energy_landscape_comparison_traits::EMD_graph&
  get_source_graph(void)
  {
    return this->m_loader->get_data(0);
  }
  inline Energy_landscape_comparison_traits::EMD_graph&
  get_target_graph(void)
  {
    return this->m_loader->get_data(1);
  }
}; 

typedef SBL::Modules::T_Earth_mover_distance_module
<EMD_input, Energy_landscape_comparison_traits>        EMD_module;







// The manager
//i===============================================================================
// First, define the manager of this application, which uses a file
// loader for conformations in a file
class My_manager : public SBL::Modules::Module_manager_base
{

public:

  typedef SBL::Modules::Module_manager_base Base;

  Transition_graph_loader          transition_graph_loader;

  EMD_module                       emd_module;

  My_manager() :
    Base("sbl-energy-landscape-comparison"), 
    transition_graph_loader("Transition Graph Loader", "Load the compressed transition graph from a XML archive.", "transition-graph")
  {
    Base::add_helper("Compare two energy landscapes through their transition graphs using a Earth Mover Distance algorithm.\nThe input consists of two compressed transition graphs.");

    Base::register_loader(transition_graph_loader);

    Base::register_module(emd_module, EMD_input(&transition_graph_loader), 
			  "Earth Mover Distance analysis...", true);

  }
};//end My_manager


// Main
//i===============================================================================
int main(int argc, char *argv[])
{
  My_manager manager;
  manager.parse_command_line(argc, argv);
  manager.run_application();
  return 0;
}
