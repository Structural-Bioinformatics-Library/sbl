#ifndef _APPLI_MANAGER_GREEDY_H_
#define _APPLI_MANAGER_GREEDY_H_

//i===============================================================================
// 0. Vertex representation
//i===============================================================================
#include <CGAL/Cartesian_d.h>
//#include "Serialized_point_d.hpp"
#include <boost/serialization/list.hpp>

typedef CGAL::Cartesian_d<double>           Kernel_dD; 
typedef CGAL::Cartesian_d<double>::Point_d  Point_dD;
//typedef T_Serialized_point_d<Kernel_dD>     SPoint_dD;
typedef Kernel_dD::Squared_distance_d       Squared_distance_dD;

// NB: use namespaces instead of prefixing by namespaces, such as
//    void boost::serialization::
namespace boost{
  namespace serialization{
    template <class Archive> 

void    serialize(Archive& ar, Point_dD& p, boost::serialization::version_type flags){

      std::list<double> coords(p.cartesian_begin(), p.cartesian_end());
      ar & boost::serialization::make_nvp("coords", coords);
      p = Point_dD(coords.size(), coords.begin(), coords.end());
    }
  }
}


struct Distance_on_Point_dD{
  typedef double   Distance_number_type;
  
  double operator()(Point_dD a, Point_dD b) {
    Squared_distance_dD dist;
    return CGAL::sqrt( dist(a,b) );
  }
};


//i===============================================================================
// Transition graph
//i===============================================================================

#include <SBL/CSB/Transition_graph_traits_with_edge_transitions.hpp>
typedef SBL::CSB::T_Transition_graph_traits_with_edge_transitions<Point_dD, double> Transition_graph_traits;

typedef Transition_graph_traits::Graph   Transition_graph;
typedef Transition_graph_traits::Minimum Transition_graph_minimum;
typedef Transition_graph_traits::Minimum Transition_graph_vertex;
//typedef Transition_graph_traits::Transition_graph_vertex_iterator Transition_graph_vertex_iterator;
//typedef Transition_graph_traits::Minima_iterator Transition_graph_vertex_iterator;
typedef boost::graph_traits<Transition_graph>::vertex_iterator Transition_graph_vertex_iterator;


// Algorithm
//i===============================================================================
#include <SBL/CADS/Earth_mover_distance_with_connectivity_constraints.hpp>


#include "Earth_mover_distance_vertex_info.hpp"
typedef T_EMD_vertex_info<Transition_graph_traits>                    EMD_vertex_info_accessor;
typedef T_Earth_mover_distance_with_connectivity_constraints<Transition_graph, Distance_on_Point_dD, EMD_vertex_info_accessor>   EMD_CC_engine;

//i===============================================================================
/* xfc:broken
#include "Transportation_plan_visu_vmd.hpp"
typedef T_Transportation_plan_vmd_visu<Graph_type, Transportation_plan> TP_vmd_visu;
*/

// Manager
//i===============================================================================

class Application_manager_greedy{
  
protected:
  // info set from command line
  std::string example_graph;// example1 or example2
  std::string source_fname, demand_fname;
  
  Algorithm_type algo_type;
  Edge_selection_strategy est;
  Recursion_mode recursion_mode;
  //Greedy_flow_vertex_info *engine;

public:
  
  Application_manager_greedy() {}
  ~Application_manager_greedy() {}
  
  
  void graphs_example1(Transition_graph& g_source, Transition_graph& g_demand);
  void graphs_example2(Transition_graph& g_source, Transition_graph& g_demand);
  

  void parse_command_line(int argc, char*argv[]);
  
  std::string  concat_source_demand_fnames(EMD_CC_engine& engine);
  void dump_xml_archive(EMD_CC_engine& engine);
  void run_application();

};

#endif
