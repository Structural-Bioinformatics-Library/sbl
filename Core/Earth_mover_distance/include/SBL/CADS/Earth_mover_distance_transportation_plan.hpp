// Copyright (c) 2008-2016 Inria Sophia Antipolis - Méditerranée (France).
// All rights reserved.
//
// This file is part of the STRUCTURAL BIOINFORMATICS LIBRARY (SBL, see http://sbl.inria.fr).
// Inria freely grants, for the duration of the copyright, the worldwide non-exclusive right
// to use this file for non-commercial research purposes only.
// This file remains at your institution and is not published, distributed, 
// or otherwise transferred or made available to other than institution employees
// and students involved in research under your supervision.
//
// NO COMMERCIAL USE, EXPLOITATION NOR DISTRIBUTION IS AUTHORIZED BY THIS LICENSE. 
// PLEASE CONTACT Inria IF SUCH USE IS DESIRED (sbl-contact@inria.fr).
//
// This file is provided "as is" and user undertakes to use the file on its own and entire liability. 
// Any express or implied warranties, including, but not limited to, the implied warranties of merchantability 
// and fitness for a particular purpose are disclaimed.
//
// You should have received a copy of the license along with SBL (see LICENSE.txt). 
// If not, see <http://sbl.inria.fr/license>
//
// Author(s)     : Frédéric Cazals <frederic.cazals@inria.fr>
//                 Dorian Mazauric <dorian.mazauric@inria.fr>
//                
//
#ifndef _SBL_CADS_EARTH_MOVER_DISTANCE_TRANSPORTATION_PLAN_HPP_
#define _SBL_CADS_EARTH_MOVER_DISTANCE_TRANSPORTATION_PLAN_HPP_

#ifndef _BOOST_SERIALIZATION_NVP_HPP_
#define _BOOST_SERIALIZATION_NVP_HPP_
#include <boost/serialization/nvp.hpp>
#endif

#ifndef _BOOST_SERIALIZATION_LIST_HPP_
#define _BOOST_SERIALIZATION_LIST_HPP_
#include <boost/serialization/list.hpp>
#endif

#ifndef _BOOST_SERIALIZATION_MAP_HPP_
#define _BOOST_SERIALIZATION_MAP_HPP_
#include <boost/serialization/map.hpp>
#endif

/**
   \file Earth_mover_distance_transportation_plan.hpp

   \brief EMD transportation plan.

   \author Frederic Cazals and Dorian Mazauric
*/


//i===============================================================================
// Simple class to record statistics
//i===============================================================================
// xfc: fix names FT_flow_cost key, FT_flow_cost value_flow, int num_edges
// xfc: record unit cost: key / value_flow???

namespace SBL
{
  namespace CADS
  {
    
    //List of classes
    template<class FT>                 class T_EMD_CC_stat_triple;
    template<class VertexRep, class FT>class T_Earth_mover_distance_transportation_plan;

    /**
       \sbl_add_package_internal_class{Earth_mover_distance,

       \class T_EMD_CC_stat_triple

       \brief Internal data structure used to store information for the transportation plan.

       \details 

       \tparam FT Number type used to represent the cost of the transportation plan.
       }
    */
    template<class FT>
    class T_EMD_CC_stat_triple
    {
    public:
      FT total_cost;
      double percentage_flow;
      unsigned num_edges;

    public:
      T_EMD_CC_stat_triple(FT m, double p, unsigned n):
	total_cost(m), percentage_flow(p), num_edges(n) {}

      template<class Archive>
      void serialize(Archive & ar, const unsigned int version)
      {
	ar & boost::serialization::make_nvp("total_cost", total_cost);
	ar & boost::serialization::make_nvp("percentage_flow", percentage_flow);
	ar & boost::serialization::make_nvp("num_edges", num_edges);
      }
    };//end class T_EMD_CC_stat_triple

    /**
       \sbl_add_package_main_class{Earth_mover_distance,T_Earth_mover_distance_transportation_plan,
       Transportation plan for the Earth Mover Distance algorithms,

       \details 
       
       It is the main output of the Earth Mover Distance algorithms
       and provides the main statistics for analyzing such
       output :

       \li source and demand statistics\,

       \li costs and flows in the transportation plan\,

       \li percentage of flows w.r.t source and demand.

       \tparam VertexRep Representation of a vertex in the input data structures of the Earth Mover Distance algorithms.

       \tparam FT Representation of the number type used for the cost of the transportation plan.

       }
    */
    //i===============================================================================
    // To record a transporation plan: we record for edges along which flow circulates 
    // two pieces of information: the flow, and the unit cost
    //
    // The VerticesInfoAccessor gives access to vertices
    // The FT distance number type.
    //i===============================================================================
    template<class VertexRep, class FT>
    class T_Earth_mover_distance_transportation_plan
    {

    public:

      typedef T_Earth_mover_distance_transportation_plan<VertexRep, FT> Self;
  
      typedef VertexRep                                                 Vertex_rep;

      typedef FT                                                        FT_flow_cost;

      // Internal types
      typedef std::pair<Vertex_rep, Vertex_rep>                         Edge_vv;
      typedef std::map<Edge_vv, FT>                                     Edge_vv_to_flow;
      typedef std::map<Edge_vv, FT>                                     Edge_vv_to_cost;
      
      // creating a tuple t: boost::make_tuple(0, 0, 0, 0.78)                      
      // accessing the 0-th value of the tuple t : get<0>(t);
      //typedef boost::tuples::tuple<int, int, FT>                        Flow_edge_with_indices;
  
      typedef T_EMD_CC_stat_triple<FT>                                  EMD_CC_stat_triple;
      
      typedef std::map<Vertex_rep, std::list<Vertex_rep>* >             Outgoing_edges_map;

    private:
      // The objective realized by the transporation plan
      FT m_objective;
      
      // The transportation plan
      FT                            m_source_flow;
      FT                            m_demand_flow;
      std::list<EMD_CC_stat_triple> stat_triples;
      Edge_vv_to_flow               edge_to_flow;
      Edge_vv_to_cost               edge_to_unit_cost;
      Outgoing_edges_map            omap;

    public:
      T_Earth_mover_distance_transportation_plan():m_source_flow(0),m_demand_flow(0){}

      void set_total_source_flow(const FT& source_flow){m_source_flow = source_flow;}
      void set_total_demand_flow(const FT& demand_flow){m_demand_flow = demand_flow;}
      
      Edge_vv_to_flow& get_edge_to_flow_map() {return edge_to_flow;}
      Edge_vv_to_cost& get_edge_to_unit_cost_map() {return edge_to_unit_cost;}

      const Edge_vv_to_flow& get_edge_to_flow_map() const {return edge_to_flow;}
      const Edge_vv_to_cost& get_edge_to_unit_cost_map() const {return edge_to_unit_cost;}
  
      // Record the objective
      void record_objective(FT obj) {m_objective = obj; }
      
      // Record info for eges: either create the entry or update it
      void record_for_edge(Vertex_rep u, Vertex_rep v, FT flow, FT cost){
    
	// check whether the edge is present
	typename Edge_vv_to_flow::iterator itf = edge_to_flow.find ( std::make_pair(u, v) );
    
	if (itf == edge_to_flow.end()){
	  edge_to_flow.insert( std::make_pair( std::make_pair(u,v), flow ) );
	  edge_to_unit_cost.insert( std::make_pair( std::make_pair(u,v), cost ) );
	} else{
	  edge_to_flow[ std::make_pair(u,v) ] = flow;
	  edge_to_unit_cost[ std::make_pair(u,v) ] = cost;
	}

	// record this edge in omap
	typename Outgoing_edges_map::iterator oit = omap.find(u);
	std::list<Vertex_rep>* l = NULL;
	if (oit == omap.end()){
	  l = new std::list<Vertex_rep>;
	  omap.insert( std::make_pair(u, l) );
	}
	else l = (*oit).second;
	// record 
	l->push_back(v);
      }

      void dump_target_vertices(std::ostream& out) const{
	typename Outgoing_edges_map::const_iterator itb = omap.begin(), ite = omap.end();
	for(; itb != ite; itb++){
	  Vertex_rep u = (*itb).first;
	  std::list<Vertex_rep>* pl = (*itb).second;
	  out << "Targets for " << u << " : ";
	  std::copy (pl->begin(), pl->end(), std::ostream_iterator<int>(out," "));
	  out << "\n";
	}
      }

      bool get_target_vertices(Vertex_rep u, std::list<Vertex_rep>*& l)const
      {
	typename Outgoing_edges_map::const_iterator oit = omap.find(u);
	if (oit == omap.end()) return false;

	l = (*oit).second;
	return true;
      }

      FT get_total_source(void)const
      {
	return this->m_source_flow;
      }

      FT get_total_demand(void)const
      {
	return this->m_demand_flow;
      }

      FT get_final_flow(void)const
      {
	return this->stat_triples.back().percentage_flow;
      }

      FT get_percentage_of_used_flow(void)const
      {
	return this->get_final_flow()/this->get_total_source();
      }

      FT get_demand_flow_ratio(void)const
      {
	return this->get_final_flow()/this->get_total_demand();
      }

      FT get_remaining_demand(void)const
      {
	if(this->get_total_demand() < this->get_final_flow())
	  return 0;
	else
	  return this->get_total_demand() - this->get_final_flow();
      }

      FT get_percentage_of_remaining_demand(void)const
      {
	return this->get_remaining_demand()/this->get_total_demand();
      }

      FT get_transportation_cost(void)const
      {
	return this->stat_triples.back().total_cost;
      }

      FT get_normalized_transportation_cost(void)const
      {
	return this->get_transportation_cost()/this->get_final_flow();
      }

      void record_triple(FT key, FT value_flow, int num_edges){
	stat_triples.push_back(EMD_CC_stat_triple(key, value_flow, num_edges) );
      }
  
      std::list<EMD_CC_stat_triple>& get_stat_triples() {return stat_triples;}
      
      void dump_summary(std::ostream& out) const;
      void dump_details(std::ostream& out) const;
      
      friend inline std::ostream& operator<<(std::ostream& out, const Self& other)
      {
	other.dump_summary(out);
  other.dump_details(out);
	return out;
      }
      
      template<class Archive>
      void serialize(Archive & ar, const unsigned int version)
      {
	ar & boost::serialization::make_nvp("stat-triples", stat_triples);
	ar & boost::serialization::make_nvp("edge-to-unit-cost", edge_to_unit_cost);
	ar & boost::serialization::make_nvp("edge-to-flow", edge_to_flow);
      }
    };//end class T_Earth_mover_distance_transportation_plan


   template<class VertexRep, class FT>
    void T_Earth_mover_distance_transportation_plan< VertexRep, FT>::dump_summary(std::ostream& out) const{
      unsigned prec = out.precision();
      out << std::setprecision(5);
      out << "Source flow: " << get_final_flow() << " / " << get_total_source() << " = " << get_percentage_of_used_flow() << std::endl;
      
      out << "Remaining demand: " << get_remaining_demand() << " / " << get_total_demand() << " = " << get_percentage_of_remaining_demand() << std::endl;
  
      out << "Ratio flow/demand: " << get_demand_flow_ratio() << std::endl;
      
      out << "Transportation cost (normalized): " << get_transportation_cost() << " / " << get_final_flow() << " = " << get_normalized_transportation_cost() << std::endl;
      out << std::setprecision(prec);     
   }

   template<class VertexRep, class FT>
    void T_Earth_mover_distance_transportation_plan< VertexRep, FT>::dump_details(std::ostream& out) const{
      typename Edge_vv_to_flow::const_iterator itb = edge_to_flow.begin(), ite = edge_to_flow.end();

      out << "\nDumping transporation plan\nFunction objective " << m_objective << "\n";
      out << "For each edge (u, v), flow and unit cost:" <<std::endl;
      out << "u v flow cost" <<std::endl;

      for(; itb != ite; itb++){
	Edge_vv e = (*itb).first;
	FT cost = edge_to_unit_cost.find(e)->second;
	out << boost::format("%d %d %f %f") % e.first % e.second % (*itb).second % cost << std::endl;
      }
    }

  
  }//end namespace CADS

}//end namespace SBL


#endif
