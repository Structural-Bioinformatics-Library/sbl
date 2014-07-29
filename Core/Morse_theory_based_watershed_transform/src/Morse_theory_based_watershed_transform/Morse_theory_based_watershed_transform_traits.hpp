#ifndef _MORSE_THEORY_BASED_WATERSHED_TRANSFORM_TRAITS_HPP_
#define _MORSE_THEORY_BASED_WATERSHED_TRANSFORM_TRAITS_HPP_


#include <SBL/CADS/ANN_metric_space_proximity_tree.hpp>
#include <SBL/CADS/ANN_meta.hpp>

#include <SBL/GT/Morse_theory_based_watershed_transform.hpp>

#include <boost/serialization/utility.hpp>

//List of classes
template <class Kernel, class DistanceBase>
struct T_Morse_theory_based_watershed_transform_traits;
class NNG_input;
class Watershed_transform_input;

template <class Kernel, class DistanceBase>
struct T_Morse_theory_based_watershed_transform_traits
{

  typedef typename Kernel::Point_d                                            Point_d;

  typedef typename Kernel::FT                                                 FT;

  typedef std::pair<Point_d,  typename Kernel::FT>                            Elevated_point;

  typedef boost::property<boost::edge_weight_t, typename DistanceBase::FT>    Edge_property;

  typedef boost::adjacency_list<boost::vecS, boost::vecS, boost::undirectedS, 
				Elevated_point, Edge_property>                Nearest_neighbors_graph;

  struct Nearest_neighbors_distance : public DistanceBase
  {
    typedef Elevated_point Point;
    inline typename DistanceBase::FT operator()(const Point& p, const Point& q)const{return DistanceBase::operator()(p.first, q.first);}
  };//end struct Distance

  template <class DistanceType>
  struct Nearest_neighbors_query : public SBL::CADS::T_ANN_meta<SBL::CADS::T_ANN_metric_space_proximity_tree<DistanceType> >
  {
    inline Nearest_neighbors_query(DistanceType& dist) : SBL::CADS::T_ANN_meta<SBL::CADS::T_ANN_metric_space_proximity_tree<DistanceType> >(dist){}
  };//end struct Nearest_neighbors_query 
  
  //For Watershed Transform Engine
  struct Elevated_graph_traits
  {
    
    typedef Nearest_neighbors_graph   Graph;

    struct Elevated_graph_function
    {

      typedef typename Kernel::FT       FT;
      static bool s_is_normalized;

      FT operator()(typename boost::graph_traits<Graph>::vertex_descriptor u, const Graph& G)const
      {
	return G[u].second;
      }
      FT operator()(typename boost::graph_traits<Graph>::edge_descriptor e, const Graph& G)const
      {
	typename boost::graph_traits<Graph>::vertex_descriptor u = boost::source(e, G);
	typename boost::graph_traits<Graph>::vertex_descriptor v = boost::target(e, G);
	//todo: option for normalization by edge length
	if(s_is_normalized)
	  return (operator()(v, G) - operator()(u, G));
	else
	  return (operator()(v, G) - operator()(u, G)) / boost::get(boost::edge_weight, G, e);
      }
    };//end struct  Elevated_graph_function
  };//end struct  Elevated_graph_traits

};//end Morse_theory_based_watershed_transform_traits

template <class Kernel, class DistanceBase>
bool 
T_Morse_theory_based_watershed_transform_traits<Kernel, DistanceBase>::
Elevated_graph_traits::Elevated_graph_function::s_is_normalized = false;


#endif
