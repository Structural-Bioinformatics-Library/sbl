#ifndef _Graph_for_PPIN_hpp_
#define _Graph_for_PPIN_hpp_

#include <iostream>  

#include <boost/format.hpp>

#include <boost/graph/properties.hpp>
#include <boost/graph/graph_traits.hpp>
#include <boost/graph/adjacency_list.hpp>
#include <boost/property_map/property_map.hpp>

using namespace boost;

// Graph definition
//i===============================================================================

// Types for vertices and edges
enum SPWC_vertex_enum {SPWC_source, SPWC_target, SPWC_generic};
enum SPWC_edge_enum {SPWC_blue_gap, SPWC_red_matched};

// Properties for edges
typedef property<edge_name_t, SPWC_edge_enum>          Edge_prop_one;
typedef property<edge_weight_t, double, Edge_prop_one> Edge_prop_two;

// Properties for vertices
enum Vertex_ijp_enum {VIJP_NULL, VIJP_TWO, VIJP_FOUR};
class Vertex_ijp_indices{
protected:
  Vertex_ijp_enum m_tag;
  unsigned m_i, m_j, m_ip, m_jp;

public:
  Vertex_ijp_indices() {m_tag = VIJP_NULL; }
  Vertex_ijp_indices(unsigned i, unsigned j){m_i=i; m_j=j; m_tag=VIJP_TWO;}
  Vertex_ijp_indices(unsigned i, unsigned j, unsigned ip, unsigned jp){m_i=i; m_j=j; m_ip=ip; m_jp=jp; m_tag=VIJP_FOUR;}
  
  unsigned get_i() const{assert(m_tag != VIJP_NULL); return m_i;}
  unsigned get_j() const{assert(m_tag != VIJP_NULL); return m_j;}
  unsigned get_ip() const{assert(m_tag==VIJP_FOUR); return m_ip;}
  unsigned get_jp() const{assert(m_tag==VIJP_FOUR); return m_jp;}
  Vertex_ijp_enum get_tag() const{return m_tag;}
  friend std::ostream& operator<<(std::ostream& os, const Vertex_ijp_indices& x)  {
    os << boost::format("Four-tuple: %d %d %d %d\n") % x.m_i % x.m_j % x.m_ip % x.m_jp << std::flush;
    return os;
}
};

// A vertex has 2 pieces of information: 
// (1) an instance of class Vertex_ijp_indices
// (2) a tag of type SPWC_vertex_enum
typedef Vertex_ijp_indices Vertex_prop_one;
//typedef property<vertex_name_t, SPWC_vertex_enum, Vertex_prop_one> Vertex_property;
typedef property<vertex_name_t, std::string, Vertex_prop_one> Vertex_property;

// Graph definition
// declaring bundled properties
// nb: bidirectionalS: to have in and out-edges
// see examples  in http://programmingexamples.net/wiki/Boost/BGL/BidirectionalGraph
typedef adjacency_list<vecS, vecS, bidirectionalS, 
		       Vertex_property, Edge_prop_two > Graph_type;


#endif
