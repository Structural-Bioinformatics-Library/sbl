//! \sbl_add_program_to_Core{sbl-emd-lrmsd.exe, Earth Mover Distance solver for conformations using lRMSD metric, Earth_mover_distance}

#include <SBL/Modules/Module_manager_base.hpp>
#include <SBL/IO/Transition_graph_loader.hpp>
#include <CGAL/Cartesian_d.h>
#include <SBL/CSB/Least_RMSD_cartesian.hpp>
#include "Earth_mover_distance_vertex_info.hpp"
#include <SBL/CSB/Transition_graph_traits_standard.hpp>
#include <SBL/CSB/Transition_graph_traits_compressed.hpp>
#include <SBL/IO/Transition_graph_serialize.hpp>
#include <SBL/Modules/Earth_mover_distance_module.hpp>
#include <boost/archive/xml_iarchive.hpp>

struct EMD_traits
{
  typedef CGAL::Cartesian_d<double>                                        Kernel_dD; 
  typedef CGAL::Cartesian_d<double>::Point_d                               Point_dD;
  typedef SBL::CSB::T_Transition_graph_traits_compressed<Point_dD, double> Transition_graph_traits;

  typedef SBL::CSB::T_Least_RMSD_cartesian_with_chirality<Point_dD>        Least_RMSD;
  struct EMD_distance_base
  {
    typedef Point_dD                Point; 
    typedef typename Least_RMSD::FT Distance_number_type;
    typedef typename Least_RMSD::FT FT;
    inline FT operator()(const Point& p, const Point& q)const
    {
      return Least_RMSD()(p, q);
    }
  };

  typedef typename Transition_graph_traits::Graph                          EMD_graph;

  typedef T_EMD_vertex_info<Transition_graph_traits>                       EMD_vertex_info_accessor;

};//end EMD_traits

namespace boost{
  namespace serialization{
    template <class Archive> 
    void serialize(Archive& ar, EMD_traits::Point_dD& p, boost::serialization::version_type flags){

      std::list<double> coords(p.cartesian_begin(), p.cartesian_end());
      ar & boost::serialization::make_nvp("coordinates", coords);
      p = EMD_traits::Point_dD(coords.size(), coords.begin(), coords.end());
    }
  }
}
typedef SBL::IO::T_Transition_graph_loader
<boost::archive::xml_iarchive,
 EMD_traits::Transition_graph_traits>  Transition_graph_loader;

class EMD_input : public SBL::Modules::Module_input
{

public:
  Transition_graph_loader* m_loader;
  
  inline EMD_input(Transition_graph_loader* loader)
    : m_loader(loader)
  {
  }

  inline EMD_traits::EMD_graph&
  get_source_graph(void)
  {
    return this->m_loader->get_data(0);
  }
  inline EMD_traits::EMD_graph&
  get_target_graph(void)
  {
    return this->m_loader->get_data(1);
  }
}; 

typedef SBL::Modules::T_Earth_mover_distance_module
<EMD_input, EMD_traits>        EMD_module;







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
    Base("sbl-emd"), 
    transition_graph_loader("Transition Graph Loader", "Load the compressed transition graph from a XML archive.", "transition-graph")
  {
    Base::add_helper("Eart Mover Distance algorithm over two transition graphs.\nThe input consists of two compressed transition graphs.");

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
