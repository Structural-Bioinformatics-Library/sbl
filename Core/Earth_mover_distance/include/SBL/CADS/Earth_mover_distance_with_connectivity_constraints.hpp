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
#ifndef  _SBL_CADS_EARTH_MOVER_DISTANCE_WITH_CONNECTIVITY_CONSTRAINTS_H_
#define  _SBL_CADS_EARTH_MOVER_DISTANCE_WITH_CONNECTIVITY_CONSTRAINTS_H_

/**
   \file Earth_mover_distance_transportation_plan.hpp

   \brief EMD CC algorithm.

   \author Frederic Cazals and Dorian Mazauric
*/


// From the Standard Template Library
#include <list>
#include <vector>
#include <string>
#include <numeric> // accumulate
#include <algorithm> // std::min and std::max

// From the Boost Graph Library
#include <boost/format.hpp>
#include <boost/regex.hpp>
#include <boost/format.hpp>

#include <fstream> 
#include <iostream>

#include <boost/archive/xml_oarchive.hpp>
#include <boost/archive/xml_iarchive.hpp>
#include <boost/graph/adj_list_serialize.hpp>

#ifndef _SBL_CADS_EARTH_MOVER_DISTANCE_TRANSPORTATION_PLAN_HPP_
#include <SBL/CADS/Earth_mover_distance_transportation_plan.hpp>
#endif

//i===============================================================================
// Rep: rep. for a source or a sink
// cost: functor computing the unit cost asssociated with a pair (source, sink)
//i===============================================================================
//todo: remove these: should be initiazed from the constructor

enum Algorithm_type { AT_regular, AT_star};
enum Edge_selection_strategy {ESS_min_cost, ESS_first_found};
enum Recursion_mode {RM_coarse, RM_refined};

  // Local types
  // This type defines the machinery to access the mass / static_mass / index of all vertices of input graphs


//i===============================================================================
// 
//i===============================================================================
template<class VerticesAccessor, class DistanceFunctor>
class T_Earth_mover_distance_with_connectivity_constraints{
public:
  
  // Graph and associated types
  
  typedef typename Graph_traits::vertex_descriptor Vertex;
  typedef typename Graph_traits::vertex_iterator   Vertices_iterator;
  typedef typename Graph_traits::adjacency_iterator Adjacent_vertices_iterator;
  
  // Distance between vertices of the Graph
  typedef  DistanceBetweenVertices                                    Distance_between_vertices;
  typedef typename Distance_between_vertices::Distance_number_type    Flow_cost_NT;

public:

  typedef T_Transportation_plan<EMDVertexInfoAccessor, DistanceBetweenVertices>  Transportation_plan;
  typedef typename Transportation_plan::EMD_CC_stat_triple                          EMD_CC_stat_triple;

// The graph type, whose nodes correspond to the sources and sinks
protected:

  // typedef std::pair<int, int> Edge;
  // one row: one vertex of g_source; one colum: one vertex from g_demand
  typedef vector< vector<double> > Flows_matrix_type;
  typedef vector< vector<Flow_cost_NT> > Costs_matrix_type;
  typedef vector< vector<bool> >  Booleans_matrix_type;

  Algorithm_type algorithm_type;
  Edge_selection_strategy edge_selection_strategy;
  Recursion_mode recursion_mode;
  
  std::string fname_source, fname_demand;
  EMDVertexInfoAccessor info_source, info_demand;
  
  // todo: keep here attributes passed acrosss functions; if not, declare as local
  double total_prod, total_demand;
  Flows_matrix_type flows;
  vector<double> sigmas;
  Booleans_matrix_type booleans;
  Costs_matrix_type costs;
  double sommeDemandesFinalTheorique;
  double sommeDemandes;
  Vertex sommetSource;
  Vertex sommetDemande;
  Flow_cost_NT borneCoutMax;
  int indiceSource; // record at each step the index of the candidate source
  int indiceDemande; // record at each step the index of the candidate demand
  int numberActiveEdges;
  std::map<double,double> Max_cost_to_percentage_map; // 1: max cost; % of associated flow
  std::map<double,double> Total_cost_to_percentage_map; // 1: total cost; % of associated flow
  std::map<double,int> Total_cost_to_num_of_edges_map; // 1: total cost; number of associated edges
  
public:
  //#warning ("TD. new graph created but not deleted, waiting a cleaner solution")
  T_Earth_mover_distance_with_connectivity_constraints()
  {
    algorithm_type = AT_regular;
    edge_selection_strategy = ESS_min_cost;
    recursion_mode = RM_refined;
  }

  inline Transportation_plan operator()(Vertices_container& source, Vertices_container& demand)const;

private:
  
  typename VerticesAccessor::FT sum_values_on_vertices(Vertices_container& C); // internal function
  
  void init_graph_related_DS(Vertices_container& source, Vertices_container& demand, std::ostream& out, unsigned verbose = 0);
  void compute_flow_unit_costs(Vertices_container& source, Vertices_container& demand);
  void initialize_internal_machinery(Vertices_container& source, Vertices_container& demand);
  
  // next edge which will receive flow
  void greedy_edge_selection_min_cost(Vertices_container& source, Vertices_container& demand);
  void greedy_edge_selection_first_found(Vertices_container& source, Vertices_container& demand);
  
  void updateBoolean_for_candidate_edges(Vertices_container& source, Vertices_container& demand);
  void updateBooleanStar_for_candidate_edges(Vertices_container& source, Vertices_container& demand);
  
  void _run_greedy(Vertices_container& source, Vertices_container& demand, Transportation_plan& tplan, Flow_cost_NT cout_inf, Flow_cost_NT cout_sup);
  
  Transportation_plan run_greedy_main(Vertices_container& source, Vertices_container& demand, std::ostream& out = std::cout, unsigned verbose = 0);

};//end class T_Earth_mover_distance_with_connectivity_constraints


// next edge which will receive flow
template<class VerticesAccessor, class DistanceFunctor>
void T_Earth_mover_distance_with_connectivity_constraints<VerticesAccessor, DistanceFunctor>::
greedy_edge_selection_min_cost(Vertices_container& source, Vertices_container& demand)
{
  int auMoinsUnCandidat = 0;
  this->indiceSource = -1;
  this->indiceDemande = -1;
  Flow_cost_NT coutCourant = this->borneCoutMax;
  Vertex v_s, v_d;
  for(Vertices_iterator it_s = VerticesAccessor::vertices_begin(source);
      it_s != VerticesAccessor::vertices_end(source); it_s++)
    {
      v_s = *it_s;
      Index_type i = VerticesAccessor::get_index(source, v_s);

      for(Vertices_iterator it_d = VerticesAccessor::vertices_begin(demand);
	  it_d != VerticesAccessor::vertices_end(demand); it_d++)
	{

	  v_d = *it_d;
	  Index_type j = VerticesAccessor::get_index(demand, v_d);
	  
	  if(this->booleans[i][j] == 1 && this->costs[i][j] < coutCourant &&
	     this->m_source_masses[v_s] > 0 && this->m_demand_masses[v_d] > 0)
	    {
	      auMoinsUnCandidat = 1;
	      this->indiceSource = i;
	      this->indiceDemande = j;
	      this->sommetSource = v_s;
	      this->sommetDemande = v_d;
	      coutCourant = this->costs[i][j];
	    }
	}
    }
  if(auMoinsUnCandidat == 0)
    this->sommeDemandes = 0;
}


// next edge which will receive flow
template<class VerticesAccessor, class DistanceFunctor>
void T_Earth_mover_distance_with_connectivity_constraints<VerticesAccessor, DistanceFunctor>::
greedy_edge_selection_first_found(Vertices_container& source, Vertices_container& demand)
{
  int auMoinsUnCandidat = 0;
  this->indiceSource = -1;
  this->indiceDemande = -1;
  Flow_cost_NT coutCourant = this->borneCoutMax;
  
  Vertex v_s, v_d;
  for(Vertices_iterator it_s = VerticesAccessor::vertices_begin(source);
      it_s != VerticesAccessor::vertices_end(source) && auMoinsUnCandidat == 0 ; it_s++)
    {
      v_s = *it_s;
      Index_type i = VerticesAccessor::get_index(source, v_s);

      for(Vertices_iterator it_d = VerticesAccessor::vertices_begin(demand);
	  it_d != VerticesAccessor::vertices_end(demand) && auMoinsUnCandidat == 0 ; it_d++)
	{

	  v_d = *it_d;
	  Index_type j = VerticesAccessor::get_index(demand, v_d);


	  if(this->booleans[i][j] == 1 && this->costs[i][j] < coutCourant &&
	     this->m_source_masses[v_s] > 0 && this->m_demand_masses[v_d] > 0)
	    {
	      auMoinsUnCandidat = 1;
	      this->indiceSource = i;
	      this->indiceDemande = j;
	      this->sommetSource = v_s;
	      this->sommetDemande = v_d;
	      coutCourant = this->costs[i][j];
	    }
	}
    }
  if(auMoinsUnCandidat == 0)
    this->sommeDemandes = 0;

}


template<class VerticesAccessor, class DistanceFunctor>
typename T_Earth_mover_distance_with_connectivity_constraints<VerticesAccessor, DistanceFunctor>::Transportation_plan
T_Earth_mover_distance_with_connectivity_constraints<VerticesAccessor, DistanceFunctor>::
operator()(Vertices_container& source, Vertices_container& demand)const
{
  return this->run_greedy_main(source, demand, std::cout, false);
}
  

template<class VerticesAccessor, class DistanceFunctor>
typename T_Earth_mover_distance_with_connectivity_constraints<VerticesAccessor, DistanceFunctor>::Transportation_plan
run_greedy_main(Vertices_container& source, Vertices_container& demand, std::ostream& out, unsigned verbose)
{
  Transportation_plan tplan;
  
  // Summarize of results
  if(verbose)
    out << boost::format("\n+++Running algo %s with edge selection %s\n\n")
      % ((this->algo_type==AT_regular)?"regular":"star") % ((this->edge_selection_strategy==ESS_min_cost)?"one":"two");

  //this->init_static_masses(); //useless since the weight of the inisital vertices do not change
  this->init_graph_related_DS(source, demand, out, verbose);
  
  this->compute_flow_unit_costs(source, demand);
  
  this->initialize_internal_machinery(source, demand);

  // Clear the maps
  this->Max_cost_to_percentage_map.clear();
  this->Total_cost_to_percentage_map.clear();
  this->Total_cost_to_num_of_edges_map.clear();
  
  if(verbose)
    out << "Running greedy_main...\n";
  
  this->_run_greedy(source, demand, tplan, 0, 0);
  this->_run_greedy(source, demand, tplan, this->borneCoutMax, this->borneCoutMax);
  this->_run_greedy(source, demand, tplan, 0, this->borneCoutMax);

  double flotMaxAvant = 0;
  std::map<double,double>::iterator
    it_flows_begin = this->Total_cost_to_percentage_map.begin(), 
    it_flows_end = this->Total_cost_to_percentage_map.end();
  std::map<double,int>::iterator  it_edges = this->Total_cost_to_num_of_edges_map.begin();
  
  for(; it_flows_begin != it_flows_end; it_flows_begin++, it_edges++){
    Flow_cost_NT key = it_flows_begin->first;
    double value_flows = it_flows_begin->second;
    int num_edges = it_edges->second;
    if(value_flows > flotMaxAvant) {
      if(verbose)
	out << boost::format("(Total cost = %.2f ; Percentage of flow = %.2f ; Number of edges = %d)\n") % 
	key % value_flows % num_edges;
      flotMaxAvant = value_flows;
      
      tplan.record_triple( key, value_flows, num_edges );

    }
  }

  return tplan;
}


template<class VerticesAccessor, class DistanceFunctor>
typename VerticesAccessor::FT
T_Earth_mover_distance_with_connectivity_constraints<VerticesAccessor, DistanceFunctor>::
sum_values_on_vertices(Vertices_container& C)
{
  
  typename VerticesAccessor::FT s = 0;
  for(Vertices_iterator it = VerticesAccessor::vertices_begin(C); it != VerticesAccessor::vertices_end(C); it++)
    s += VerticesAccessor::get_mass(C, *it);
  
  return s;
}

template<class VerticesAccessor, class DistanceFunctor>
void T_Earth_mover_distance_with_connectivity_constraints<VerticesAccessor, DistanceFunctor>::init_graph_related_DS(Vertices_container& source, Vertices_container& demand, std::ostream& out, unsigned verbose)
{
  this->total_prod = this->sum_values_on_vertices(source);
  this->total_demand = this->sum_values_on_vertices(demand);

  if(verbose)
    {
      out << boost::format("g_source: nb of vertices = %d and nb of edges = %d\n") % VerticesAccessor::get_number_of_vertices(source) % VerticesAccessor::get_number_of_edges(source);
      out << boost::format("Total production = %.2f\n") % this->total_prod;
      out << boost::format("g_demand: nb of vertices = %d and nb of edges = %d\n")  VerticesAccessor::get_number_of_vertices(demand) % VerticesAccessor::get_number_of_edges(demand);
      out << boost::format("Total demand = %.2f\n") % this->total_demand;
    }

  // Initialization of (unitary) costs and borneCoutMax
  this->borneCoutMax = 1;
  unsigned int size_s = VerticesAccessor::get_number_of_vertices(source);
  unsigned int size_d = VerticesAccessor::get_number_of_vertices(demand);
  this->costs.resize(size_s);
  for(int i = 0; i < size_s; i++)
    this->costs[i].resize(size_d, 1);
  
  
  // Initialization of the flows and demands matrices
  this->flows.resize(size_s);
  this->sigmas.resize(size_s);
  this->booleans.resize(size_s);
  
  // Initialization of the two matrices, on a per-row basis, and the vector of sigmas
  for(int i=0; i < size_s; i++)
    {
      this->flows[i].resize(size_d, 0.);
      this->sigmas[i] = 0.;
      this->booleans[i].resize(size_d, true);
    }
}


template<class VerticesAccessor, class DistanceFunctor>
void
T_Earth_mover_distance_with_connectivity_constraints<VerticesAccessor, DistanceFunctor>::
compute_flow_unit_costs(Vertices_container& source, Vertices_container& demand)
{
  Vertex v_s, v_d; // source and demand
  
  for(Vertices_iterator sib = VerticesAccessor::vertices_begin(source);
      sib != VerticesAccessor::vertices_end(source); sib++)
    {
      v_s = *sib;
      
      for(Vertices_iterator dib =  VerticesAccessor::vertices_begin(demand);
	  dib != VerticesAccessor::vertices_end(demand); dib++)
	{
	  v_d = *dib;
	  
	  Flow_cost_NT d = this->m_dist(Vertices_info_accessor::get_value(source, v_s),
					Vertices_info_accessor::get_value(demand, v_d));

	  this->costs[Vertices_info_accessor::get_index(v_s)][Vertices_info_accessor::get_index(v_d)] = d;
      
	  if(d > this->borneCoutMax)
	    this->borneCoutMax = d;
	}
    }
  this->borneCoutMax *= this->total_demand;
}






template<class VerticesAccessor, class DistanceFunctor>
void T_Earth_mover_distance_with_connectivity_constraints<VerticesAccessor, DistanceFunctor>::initialize_internal_machinery(Vertices_container& source, Vertices_container& demand)
{  
  for(Vertex_to_mass_map_iterator it = this->m_source_masses.begin();
      it != this->m_source_masses.end(); it++)
    it->second = VerticesAccessor::get_mass(source, it->first);
  this->indiceSource = -1;


  
  this->sommeDemandes = 0;
  for(Vertex_to_mass_map_iterator it = this->m_demand_masses.begin();
      it != this->m_demand_masses.end(); it++)
    {
      it->second = VerticesAccessor::get_mass(target, it->first);
      this->sommeDemandes += it->second;
    }
  this->sommeDemandesFinalTheorique = this->sommeDemandes;
  this->indiceDemande = -1;

  
  this->numberActiveEdges = 0;
  
  unsigned int size_s = VerticesAccessor::get_number_of_vertices(source);
  unsigned int size_d = VerticesAccessor::get_number_of_vertices(demand);
  for(int i = 0 ; i < size_s ; i++)
    for(int j = 0 ; j < size_d ; j++)
      {
	this->flows[i][j] = 0;
	this->sigmas[i] = 0;
	this->booleans[i][j] = true;
      }  
}

template<class VerticesAccessor, class DistanceFunctor>
void T_Earth_mover_distance_with_connectivity_constraints<VerticesAccessor, DistanceFunctor>::updateBooleanStar_for_candidate_edges(Vertices_container& source, Vertices_container& demand)
{
  Vertex v_s, v_d;

  for(Vertices_iterator it_s = VerticesAccessor::vertices_begin(source);
      it_s != VerticesAccessor::vertices_end(source); it_s++)
    {
      v_s = *it_s;
      Index_type i = VerticesAccessor::get_index(source, v_s);
      for(Vertices_iterator it_d = VerticesAccessor::vertices_begin(demand);
	  it_d != VerticesAccessor::vertices_end(demand); it_d++)
	{
	  v_d = *it_d;
	  Index_type j = VerticesAccessor::get_index(demand, v_d);
	  
	  if(this->m_source_masses[v_s] != VerticesAccessor::get_mass(source, v_s) && 
	     this->m_demand_masses[v_d] != VerticesAccessor::get_mass(demand, v_d)) 
	    booleans[i][j] = 0;
	}
    }
}





template<class VerticesAccessor, class DistanceFunctor>
void T_Earth_mover_distance_with_connectivity_constraints<VerticesAccessor, DistanceFunctor>::updateBoolean_for_candidate_edges(Vertices_container& source, Vertices_container& demand)
{
  Vertex v_s, v_d, v_ss, v_dd;
  if(this->sigmas[this->indiceSource] - this->flows[this->indiceSource][this->indiceDemande] == 0)
    {
      for(Vertices_iterator it_d = VerticesAccessor::vertices_begin(demand);
	  it_d != VerticesAccessor::vertices_end(demand); it_d++)
	{
	  v_d = *it_d;
	  Index_type j = VerticesAccessor::get_index(demand, v_d);
	  this->booleans[this->indiceSource][j] = 0;
	}
      
      for(Adjacent_vertices_iterator it_vd = VerticesAccessor::vertices_begin(demand, this->sommetDemande);
	  it_vd != VerticesAccessor::vertices_end(demand, this->sommetDemande); it_vd++)
	{
	  v_d = *it_vd;
	  Index_type j = VerticesAccessor::get_index(demand, v_d);
	  this->booleans[this->indiceSource][j] = 1;
	}
    
      for(Adjacent_vertices_iterator it_vs = VerticesAccessor::vertices_begin(source, this->sommetSource);
	  it_vs != VerticesAccessor::vertices_end(source, this->sommetSource); it_vs++)
	{
	  v_s = *it_vs;
	  Index_type i = VerticesAccessor::get_index(source, v_s);
	  if(this->sigmas[i] == 0)
	    {
	      for(Vertices_iterator it_d_2 = VerticesAccessor::vertices_begin(demand);
		  it_d_2 != VerticesAccessor::vertices_end(demand); it_d_2++)
		{
		  v_d = *it_d_2;
		  Index_type j = VerticesAccessor::get_index(demand, v_d);
		  bool pasVoisinDeSommetDemande = true;
		  for(Adjacent_vertices_iterator it_vd_2 = VerticesAccessor::vertices_begin(demand, this->sommetDemande);
		      it_vd_2 != VerticesAccessor::vertices_end(demand, this->sommetDemande); it_vd_2++)
		    {
		      v_dd = *it_vd_2;
		      Index_type jj = VerticesAccessor::get_index(demand, v_dd);
		      if(j == jj)
			pasVoisinDeSommetDemande = false;
		  
		    }
		  
		  if(j == this->indiceDemande)
		    pasVoisinDeSommetDemande = false;
	  	  if(pasVoisinDeSommetDemande)
		    this->booleans[i][j] = 0;
		
		}
	    }
	}
    }
  else
    {
      for(Adjacent_vertices_iterator it_vd_3 = VerticesAccessor::vertices_begin(demand, this->sommetDemande);
	  it_vd_3 != VerticesAccessor::vertices_end(demand, this->sommetDemande); it_vd_3++)
	{
	  v_d = *it_vd_3;
	  Index_type j = VerticesAccessor::get_index(demand, v_d);
	  this->booleans[this->indiceSource][j] = 1;
	}

    
      for(Adjacent_vertices_iterator it_vs_2 = VerticesAccessor::vertices_begin(source, this->sommetSource);
	  it_vs_2 != VerticesAccessor::vertices_end(source, this->sommetSource); it_vs_2++)
	{
	  v_s = *it_vs_2;
	  Index_type i = VerticesAccessor::get_index(source, v_s);
	  if(this->sigmas[i] == 0)
	    {
	      
	      for(Adjacent_vertices_iterator it_vd_4 = VerticesAccessor::vertices_begin(demand, this->sommetDemande);
		  it_vd_4 != VerticesAccessor::vertices_end(demand, this->sommetDemande); it_vd_4++)
		{
		  v_d = *it_vd_4;
		  Index_type j = VerticesAccessor::get_index(demand, v_d);
		  
		  if(this->booleans[i][j] == 0)
		    {
		      this->booleans[i][j] = 1;
    
		      for(Adjacent_vertices_iterator it_vs_3 = VerticesAccessor::vertices_begin(source, v_s);
			  it_vs_3 != VerticesAccessor::vertices_end(source, v_s); it_vs_3++)
			{
			  v_ss = *it_vs_3;
			  Index_type k = VerticesAccessor::get_index(source, v_ss);
			  if(this->sigmas[k] > 0 && this->booleans[k][j] == 0)
			    this->booleans[i][j] = 0;
			}//end for adjacent vertices of v_s
		    }//end if booleans (i,j) == 0
		}//end for adjacent vertices of selected vertex of demand
	    }//end if sigma of i is 0
	}//end for adjacent vertices of selected vertex of source
    }//end else this->sigmas[this->indiceSource] - this->flows[this->indiceSource][this->indiceDemande] == 0
}


//run_greedy(bool star, int edge_selection_version, Flow_cost_NT cout_inf, Flow_cost_NT cout_sup) {
template<class VerticesAccessor, class DistanceFunctor>
void T_Earth_mover_distance_with_connectivity_constraints<VerticesAccessor, DistanceFunctor>::
_run_greedy(Vertices_container& source, Vertices_container& demand, Transportation_plan& tplan, Flow_cost_NT cout_inf, Flow_cost_NT cout_sup)
{  
  //PATCH: if the cout inf is larger than cout sup, it is approximation error: do nothing
  if(cout_sup < cout_inf)
    return;

  Flow_cost_NT flotTotal = 0;
  Flow_cost_NT coutTotal = 0;
  Flow_cost_NT coutMax = (cout_inf + cout_sup)/2.0;

  this->initialize_internal_machinery(source, demand);

  //WARNING: I comment out this condition since it forbids to run the
  //two first calls of _run_greedy with cout_inf = cout_sup = 0 and
  //cout_inf = cout_sup = BorneCoutMax. With the next condition, it
  //happens that the two vertices with the maximal mass cannot be
  //compared because their cost is just over coutMax, that was at most
  //BorneCoutMax / 2

  // if(cout_inf < coutMax && coutMax < cout_sup) {


  while(this->sommeDemandes > 0 && coutTotal <= coutMax)
    {
      // version of the edge selection algorithm
      //NB: sets indiceSource/sommetSource, and indiceDemande/sommetDemande
      if(this->edge_selection_strategy == ESS_min_cost)
	this->greedy_edge_selection_min_cost(source, demand);
      else
	this->greedy_edge_selection_first_found(source, demand);
      ;
    double valeurFlotIndiceSource = this->m_source_masses[sommetSource];
    double valeurFlotIndiceDemande = this->m_demand_masses[sommetDemande];
    
    if(this->sommeDemandes > 0 && coutTotal + std::min(valeurFlotIndiceSource, valeurFlotIndiceDemande) * this->costs[this->indiceSource][this->indiceDemande] <= coutMax)
      {
	this->sommeDemandes -= std::min(valeurFlotIndiceSource, valeurFlotIndiceDemande);
	if(this->flows[this->indiceSource][this->indiceDemande] <= 0) 
	  this->numberActiveEdges++;
	
	//xfc: move into Transportation_plan?
	this->flows[this->indiceSource][this->indiceDemande] += std::min(valeurFlotIndiceSource, valeurFlotIndiceDemande);
	
	tplan.record_for_edge(this->indiceSource, this->indiceDemande, 	
			      this->flows[this->indiceSource][this->indiceDemande], 
			      this->costs[this->indiceSource][this->indiceDemande]);
	
	this->m_source_masses[this->sommetSource] = std::max(valeurFlotIndiceSource-valeurFlotIndiceDemande, 0);
	this->m_demand_masses[this->sommetDemande] = std::max(valeurFlotIndiceDemande - valeurFlotIndiceSource, 0);
	
	this->sigmas[this->indiceSource] += std::min(valeurFlotIndiceSource, valeurFlotIndiceDemande);
	this->updateBoolean_for_candidate_edges(source, demand);
	if(this->algorithm_type == AT_star)
	  this->updateBooleanStar_for_candidate_edges(source, demand); // if star variant of the algorithm
     
	flotTotal += std::min(valeurFlotIndiceSource, valeurFlotIndiceDemande);
	coutTotal += std::min(valeurFlotIndiceSource, valeurFlotIndiceDemande) * this->costs[this->indiceSource][this->indiceDemande];
      } 
    else
      this->sommeDemandes = 0;
    }//while sommeDemandes>0 and coutTotal<=coutMax

  
  this->Max_cost_to_percentage_map[coutMax] = (100.*flotTotal)/this->sommeDemandesFinalTheorique;
  this->Total_cost_to_percentage_map[coutTotal] = (100.*flotTotal)/this->sommeDemandesFinalTheorique;
  this->Total_cost_to_num_of_edges_map[coutTotal] = this->numberActiveEdges;
    
  //if cout_sup is not larger than cout_inf, we stop the recursion
  if(cout_sup <= cout_inf)
    return;
  //if coutMax is out of bound, it is approximation error, so stop the recursion
  if(coutMax <= cout_inf || cout_sup <= coutMax)
    return;

  // recursive calls
  if(this->Max_cost_to_percentage_map[coutMax] > this->Max_cost_to_percentage_map[cout_inf]) 
    this->_run_greedy(source, demand, tplan, cout_inf,coutMax);
  
  if(this->Max_cost_to_percentage_map[coutMax] < this->Max_cost_to_percentage_map[cout_sup]) 
    if(this->recursion_mode == RM_refined)
      this->_run_greedy(source, demand, tplan, coutMax, cout_sup);
  
}




#endif
