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

using namespace SBL::CADS;

 // are the conditions in the input graph violated?, wrt 2 input graphs; one or two...

template<class Graph, class TransportationPlan>
struct T_Earth_mover_distance_connectivity_constraints_checker{

  // enum Vertex_label {VL_source, VL_demand}; // the label to be attached to vertices
  // bundle the Vertex_label to the vertices of the graph data structure to be used internally
  // http://www.boost.org/doc/libs/1_46_0/libs/graph/doc/bundles.html

  // Graph and associated types
  typedef boost::graph_traits<Graph>                Graph_traits;
  
  typedef typename Graph_traits::vertex_descriptor  Vertex_descriptor;
  typedef typename Graph_traits::vertices_size_type Vertex_index;

  typedef typename Graph_traits::edge_descriptor Edge_descriptor;

  typedef typename Graph_traits::vertex_iterator   Vertex_iterator;
  typedef typename Graph_traits::edge_iterator     Edge_iterator;

  typedef typename Graph_traits::adjacency_iterator Adjacency_iterator;


  // Retrieve the types defined in the transport plan
  typedef TransportationPlan Transportation_plan;
  typedef typename Transportation_plan::Flow_cost_NT            Flow_cost_NT;
  typedef typename Transportation_plan::Edge_vv                 Edge_vv;
  typedef typename Transportation_plan::Edge_vv_to_flow         Edge_vv_to_flow;

  //A UF vertec contains a const reference to a protein.
  //typedef T_Union_find_contains<Vertex_descriptor> Union_find;
  //typedef Union_find::Vertex                       Vertex;
  typedef T_Union_find_contains_with_map<Vertex_descriptor> Union_find;
  typedef typename Union_find::Vertex               Vertex;

  // typedef typename TransportationPlan::Cost_NT Cost_NT;
  // typedef std::vector< std::vector<double> > Flows_matrix_type;

  float fraction_of_valid_vertices, fraction_of_valid_edges;
  
  // Flows_matrix_type flows;
  T_Earth_mover_distance_connectivity_constraints_checker(const Graph& g_source, const Graph& g_demand, Transportation_plan& tplan, std::ostream& out = std::cout, unsigned verbose = false);

  unsigned connectivity_check_for_vertex_set_of_demand_graph(std::list<Vertex_descriptor>& all, const Graph& g_demand);

  // class serialization
  template<class Archive>
  void serialize(Archive & ar, const unsigned int version)
    {
      ar & boost::serialization::make_nvp("fraction_of_valid_vertices", fraction_of_valid_vertices);
      ar & boost::serialization::make_nvp("fraction_of_valid_edges", fraction_of_valid_edges);
    }

  void dump_xml_archive(std::string ofname){
    std::ofstream out(ofname.c_str());

    boost::archive::xml_oarchive* poa = new boost::archive::xml_oarchive(out);
    *poa << boost::serialization::make_nvp("connectivity_checker", *this);
    delete poa;
    // archive and stream closed when destructors are called
  }
};

/*

consider a connected subgraph S:

take the union U of demand vertices pointed by the outgoing edges from vertices of S
compute the subgraph induced graph by U
make sure it is connected

 */

// check whether a set of vertices of the demand graph define a connected induced graph:
// xfc todo:missing a union-find
template<class Graph, class TransportationPlan>
unsigned T_Earth_mover_distance_connectivity_constraints_checker<Graph, TransportationPlan>::
 connectivity_check_for_vertex_set_of_demand_graph(std::list<Vertex_descriptor>& all, const Graph& g_demand){

  if (all.size() == 1) return true;
  
  //Fill the Union-Find structure
  Union_find UF;
  typename std::list<Vertex_descriptor>::iterator itb = all.begin(), ite = all.end(), next;
  for(; itb != ite; itb++)
    UF.make_set( *itb );
  
  // run one union for each edge of the demand graph
  // unsigned n = all.size();
  itb = all.begin(); ite = all.end();
  // check all pairs of edges
  for(; itb != ite; itb++){
    for(next = itb; next != ite; next++)
      if(next != itb)
	if (boost::edge(*itb, *next, g_demand).second){
	  UF.union_sets( UF.find_vertex(*itb), UF.find_vertex(*next));
      }
  }    // pairs of vertices
  
  return UF.get_number_of_independent_sets();
}



template<class Graph, class TransportationPlan>

T_Earth_mover_distance_connectivity_constraints_checker<Graph, TransportationPlan>::
T_Earth_mover_distance_connectivity_constraints_checker(const Graph& g_source, const Graph& g_demand, Transportation_plan& tplan, std::ostream& out, unsigned verbose)
{

  fraction_of_valid_vertices = 0.;
  fraction_of_valid_edges = 0.;
  
  if(verbose)
    out << "STEP: checking connectivity constraints...\n";

  //tplan.dump_target_vertices();
  unsigned num_edges = 0, num_edges_cc_valid = 0;

  // checking for all edges of the source graph
  if(verbose)
    out << "-- Number of c.c. for edges of the input graph: ";
  std::pair<Edge_iterator, Edge_iterator>  iters_source = boost::edges(g_source);
  for(Edge_iterator eib = iters_source.first; eib != iters_source.second; eib++) {
    Edge_descriptor e = *eib; 
    Vertex_descriptor u = source(e, g_source), v = target(e, g_source);
    
    std::list<Vertex_descriptor> *plu, *plv, lu, lv, all;
    bool target_u = tplan.get_target_vertices(u, plu);
    bool target_v = tplan.get_target_vertices(v, plv);
 
    /*
    std::cout << "checking edge of the input graph" << u << " - " << v << "\n";
    std::cout << "\nlist for " << u << " : ";
    std::copy (plu->begin(), plu->end(), std::ostream_iterator<int>(std::cout," "));
    std::cout << "\nlist for " << v << " : ";
    std::copy (plv->begin(), plv->end(), std::ostream_iterator<int>(std::cout," "));
    std::cout << "\n\n";
    */

    // both vertices u and v from source graphexport : 
    // compute the union of target vertices into all
    if (target_u && target_v){
      num_edges++;
      plu->sort(); lu = *plu;
      plv->sort(); lv = *plv;
      all = lu;
      all.merge(lv); // nb: merge will empty  lv

      unsigned num_cc = connectivity_check_for_vertex_set_of_demand_graph(all, g_demand);
      if(verbose)
	out << num_cc << " ";
      if(num_cc == 1)
	num_edges_cc_valid++;
    }
  } // all edges
  fraction_of_valid_edges = float(num_edges_cc_valid)/num_edges;
  
  if(verbose)
    out << boost::format("\nFraction of edges exporting into a connected induced graph: %.3f\n") % fraction_of_valid_edges;
  
  // for the nodes
  if(verbose)
    out << "-- Number of c.c. for vertices of the input graph: ";
  unsigned num_vertex = 0, num_vertex_cc_valid = 0;
  std::pair<Vertex_iterator, Vertex_iterator> iters_source_vertex = boost::vertices(g_source);
  for(Vertex_iterator itv = iters_source_vertex.first; itv != iters_source_vertex.second; itv++) {
   
    Vertex_descriptor u = *itv;
    std::list<Vertex_descriptor> *plu, all_vertex;
    bool target_u = tplan.get_target_vertices(u, plu);
    if(target_u) {
      num_vertex++;
      all_vertex = *plu;
      unsigned num_cc_vertex = connectivity_check_for_vertex_set_of_demand_graph(all_vertex, g_demand);
      if(verbose)
	out << num_cc_vertex << " ";
      if(num_cc_vertex == 1)
      num_vertex_cc_valid++;
    }
  }
  fraction_of_valid_vertices = float(num_vertex_cc_valid)/num_vertex;
  if(verbose)
    out << boost::format("\nFraction of vertices exporting into a connected induced graph %.3f\n") % fraction_of_valid_vertices;

}


#endif
