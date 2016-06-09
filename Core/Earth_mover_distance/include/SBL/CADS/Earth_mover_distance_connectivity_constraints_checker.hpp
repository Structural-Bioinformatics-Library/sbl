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
#ifndef _SBL_CADS_EARTH_MOVER_DISTANCE_CONNECTIVITY_CONSTRAINTS_CHECKER_HPP_
#define _SBL_CADS_EARTH_MOVER_DISTANCE_CONNECTIVITY_CONSTRAINTS_CHECKER_HPP_


/**
   \file Earth_mover_distance_connectivity_constraints_checker.hpp

   \brief EMD CC checker.

   \author Frederic Cazals and Dorian Mazauric
*/


#include <algorithm>
#include <iterator>

#include <boost/pending/disjoint_sets.hpp>
#include <boost/graph/incremental_components.hpp>
#include <boost/format.hpp>

#include <SBL/CADS/Union_find.hpp>

namespace SBL
{
  namespace CADS
  {

    //List of classes
    template<class EarthMoverDistance>
    class T_Earth_mover_distance_connectivity_constraints_checker;

    /**
       \sbl_add_package_internal_class{Earth_mover_distance,

       \class T_Earth_mover_distance_connectivity_constraints_checker

       \brief Functor measuring the violation of the connectivity constraints of any Earth Mover Distance algorithm.

       \details It retourns two statistics :

       \li the number of paired vertices that have not the same
       connectivity (same out going edges)\,

       \li the number of edges of an input that have no counterpart in
       the other input.

       \tparam EarthMoverDistance Representation of one of the Earth
       Mover Distance algorithm : SBL::CADS::T_Earth_mover_distance or
       SBL::CADS::T_Earth_mover_distance_with_connectivity_constraints
       (in this latter case\, there should be no violation).

       }
    */
    template<class EarthMoverDistance>
    class T_Earth_mover_distance_connectivity_constraints_checker
    {

      //Types

    public:

      // enum Vertex_label {VL_source, VL_demand}; // the label to be attached to vertices
      // bundle the Vertex_label to the vertices of the graph data structure to be used internally
      // http://www.boost.org/doc/libs/1_46_0/libs/graph/doc/bundles.html
      
      typedef T_Earth_mover_distance_connectivity_constraints_checker<EarthMoverDistance> Self;

      typedef typename EarthMoverDistance::Vertices_container                             Vertices_container;

      typedef typename EarthMoverDistance::Transportation_plan                            Transportation_plan;

      typedef std::pair<double, double>                                                   result_type;

    private:
      
      typedef typename EarthMoverDistance::Vertices_accessor                              Vertices_accessor;
      
      typedef typename Vertices_accessor::Vertex_rep                                      Vertex_rep;
      
      typedef typename Vertices_accessor::Vertices_iterator                               Vertices_iterator;

      typedef typename Vertices_accessor::Adjacent_vertices_iterator                      Adjacent_vertices_iterator;

      typedef T_Union_find_contains_with_map<Vertex_rep>                                  Union_find;

      //Attributes
      
    private:

      //Parameters

      static bool           s_verbose;

      static std::ostream*  s_log;

      //Constructor
      
    public:
  
      inline T_Earth_mover_distance_connectivity_constraints_checker(void);

      //Parameters
      
    public:

      static inline void set_verbose_mode(unsigned verbose);

      static inline void set_log(std::ostream& out);

      //Functor

    public:

      inline result_type operator()(const Vertices_container& source, const Vertices_container& demand, const Transportation_plan& tplan)const;

      //Internal

    private:

      inline unsigned connectivity_check_for_vertex_set_of_demand_graph(std::list<Vertex_rep>& all, const Vertices_container& demand)const;

    };//end class T_Earth_mover_distance_connectivity_constraints_checker

    //Implementation

    template<class EarthMoverDistance>
    bool
    T_Earth_mover_distance_connectivity_constraints_checker<EarthMoverDistance>::s_verbose = false;
    
    template<class EarthMoverDistance>
    std::ostream*
    T_Earth_mover_distance_connectivity_constraints_checker<EarthMoverDistance>::s_log = &std::cout;

    template<class EarthMoverDistance>
    T_Earth_mover_distance_connectivity_constraints_checker<EarthMoverDistance>::
    T_Earth_mover_distance_connectivity_constraints_checker(void)
    {
    }
    
    template<class EarthMoverDistance>
    void
    T_Earth_mover_distance_connectivity_constraints_checker<EarthMoverDistance>::
    set_verbose_mode(unsigned verbose)
    {
      if(verbose > 3)
	Self::s_verbose = 3;
      else
	Self::s_verbose = verbose;
    }
    
    template<class EarthMoverDistance>
    void
    T_Earth_mover_distance_connectivity_constraints_checker<EarthMoverDistance>::
    set_log(std::ostream& out)
    {
      Self::s_log = &out;
    }
    
    template<class EarthMoverDistance>
    typename T_Earth_mover_distance_connectivity_constraints_checker<EarthMoverDistance>::result_type
    T_Earth_mover_distance_connectivity_constraints_checker<EarthMoverDistance>::
    operator()(const Vertices_container& source, const Vertices_container& demand, const Transportation_plan& tplan)const
    {
      result_type res(0, 0);
  
      if(Self::s_verbose % 2 == 1)
	*Self::s_log << "STEP: checking connectivity constraints...\n";

      //tplan.dump_target_vertices();
      unsigned num_edges = 0, num_edges_cc_valid = 0;

      // checking for all edges of the source graph
      if(Self::s_verbose % 2 == 1)
	*Self::s_log << "-- Number of c.c. for edges of the input graph: ";

      //Do not process twice the edges
      std::set<Vertex_rep> visited_vertices;
      for(Vertices_iterator it = Vertices_accessor::vertices_begin(source);
	  it != Vertices_accessor::vertices_end(source); it++)
	{
	  Vertex_rep u = *it;
	  visited_vertices.insert(u);
	  for(Adjacent_vertices_iterator eib = Vertices_accessor::vertices_begin(source, u);
	      eib != Vertices_accessor::vertices_end(source, u); eib++)
	    {
	      Vertex_rep v = *eib;
	      if(u != v && visited_vertices.find(v) != visited_vertices.end())
		continue;
	  
	      std::list<Vertex_rep> *plu, *plv, lu, lv, all;
	      bool target_u = tplan.get_target_vertices(u, plu);
	      bool target_v = tplan.get_target_vertices(v, plv);
	  
	      // both vertices u and v from source graphexport : 
	      // compute the union of target vertices into all
	      if (target_u && target_v)
		{
		  num_edges++;
		  plu->sort(); lu = *plu;
		  plv->sort(); lv = *plv;
		  all = lu;
		  all.merge(lv); // nb: merge will empty  lv
	    
		  unsigned num_cc = this->connectivity_check_for_vertex_set_of_demand_graph(all, demand);
		  if(Self::s_verbose % 2 == 1)
		    *Self::s_log << num_cc << " ";
		  if(num_cc == 1)
		    num_edges_cc_valid++;
		}
	      
	    }//all adjacent vertices
	} // all vertices

      if(num_edges > 0)
	res.second = double(num_edges_cc_valid)/num_edges;
      else
	res.second = 0;
      
      if(Self::s_verbose % 2 == 1)
	*Self::s_log << boost::format("\nFraction of edges exporting into a connected induced graph: %.3f\n") % res.second;
  
      // for the nodes
      if(Self::s_verbose % 2 == 1)
	*Self::s_log << "-- Number of c.c. for vertices of the input graph: ";
      
      unsigned num_vertex = 0, num_vertex_cc_valid = 0;
      for(Vertices_iterator itv = Vertices_accessor::vertices_begin(source);
	  itv != Vertices_accessor::vertices_end(source); itv++)
	{
   
	  Vertex_rep u = *itv;
	  std::list<Vertex_rep> *plu, all_vertex;
	  bool target_u = tplan.get_target_vertices(u, plu);
	  if(target_u)
	    {
	      num_vertex++;
	      all_vertex = *plu;
	      unsigned num_cc_vertex = this->connectivity_check_for_vertex_set_of_demand_graph(all_vertex, demand);
	      if(Self::s_verbose % 2 == 1)
		*Self::s_log << num_cc_vertex << " ";
	      if(num_cc_vertex == 1)
		num_vertex_cc_valid++;
	    }
	}

      if(num_vertex > 0)
	res.first = double(num_vertex_cc_valid)/num_vertex;
      else
	res.first = 0;
      
      if(Self::s_verbose % 2 == 1)
	*Self::s_log << boost::format("\nFraction of vertices exporting into a connected induced graph %.3f\n") % res.first;

      return res;
    }
    
    /*

      consider a connected subgraph S:

      take the union U of demand vertices pointed by the outgoing edges from vertices of S
      compute the subgraph induced graph by U
      make sure it is connected

    */

    // check whether a set of vertices of the demand graph define a connected induced graph:
    // xfc todo:missing a union-find
    template<class EarthMoverDistance>
    unsigned T_Earth_mover_distance_connectivity_constraints_checker<EarthMoverDistance>::
    connectivity_check_for_vertex_set_of_demand_graph(std::list<Vertex_rep>& all, const Vertices_container& demand)const
    {

      if (all.size() == 1) return true;
  
      //Fill the Union-Find structure
      Union_find UF;
      typename std::list<Vertex_rep>::iterator itb = all.begin(), ite = all.end(), next;
      for(; itb != ite; itb++)
	UF.make_set( *itb );
  
      // run one union for each edge of the demand graph
      // unsigned n = all.size();
      itb = all.begin(); ite = all.end();
      // check all pairs of edges
      for(; itb != ite; itb++)
	{
	  for(next = itb; next != ite; next++)
	    if(next != itb)
	      if(Vertices_accessor::are_adjacent(demand, *itb, *next))
		UF.union_sets( UF.find_vertex(*itb), UF.find_vertex(*next));
	}    // pairs of vertices
  
      return UF.get_number_of_independent_sets();
    }

  }//end namespace CADS

}//end namespace SBL


#endif
