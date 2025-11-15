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
   \file Earth_mover_distance_with_connectivity_constraints.hpp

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

#ifndef _SBL_CADS_EARTH_MOVER_DISTANCE_HPP_
#include <SBL/CADS/Earth_mover_distance.hpp>
#endif

namespace SBL
{
  namespace CADS
  {

    //List of classes
    template<class VerticesAccessor, class DistanceFunctor>
    class T_Earth_mover_distance_with_connectivity_constraints;

    enum EMD_algorithm_type : unsigned
      {
	EMD_regular,
	EMD_star
      };
      
    enum EMD_edge_selection_strategy : unsigned
      {
	EMD_min_cost,
	EMD_first_found
      };
      
    enum EMD_recursion_mode : unsigned
      {
	EMD_no_recursion,
	EMD_coarse,
	EMD_refined
      };

  }//end namespace CADS

}//end namespace SBL

namespace std
{
  inline std::istream& operator>>(std::istream& in, SBL::CADS::EMD_algorithm_type& algo)
  {
    std::string s;
    in >> s;
    if(s.compare("reg") == 0)
      algo = SBL::CADS::EMD_regular;
    else if(s.compare("star") == 0)
      algo = SBL::CADS::EMD_star;
    return in;
  }
  inline std::ostream& operator<<(std::ostream& out, const SBL::CADS::EMD_algorithm_type& algo)
  {
    switch(algo)
      {
      case SBL::CADS::EMD_regular : out << "reg"; break;
      case SBL::CADS::EMD_star : out << "star"; break;
      }
    return out;
  }
  inline std::istream& operator>>(std::istream& in, SBL::CADS::EMD_edge_selection_strategy& edge_sel)
  {
    std::string s;
    in >> s;
    if(s.compare("min-cost") == 0)
      edge_sel = SBL::CADS::EMD_min_cost;
    else if(s.compare("first-found") == 0)
      edge_sel = SBL::CADS::EMD_first_found;
    return in;
  }
  inline std::ostream& operator<<(std::ostream& out, const SBL::CADS::EMD_edge_selection_strategy& edge_sel)
  {
    switch(edge_sel)
      {
      case SBL::CADS::EMD_min_cost : out << "min-cost"; break;
      case SBL::CADS::EMD_first_found : out << "first-found"; break;
      }
    return out;
  }
  inline std::istream& operator>>(std::istream& in, SBL::CADS::EMD_recursion_mode& rec_mode)
  {
    std::string s;
    in >> s;
    if(s.compare("norec") == 0)
      rec_mode = SBL::CADS::EMD_no_recursion;
    if(s.compare("coarse") == 0)
      rec_mode = SBL::CADS::EMD_coarse;
    else if(s.compare("refined") == 0)
      rec_mode = SBL::CADS::EMD_refined;
    return in;
  }
  inline std::ostream& operator<<(std::ostream& out, const SBL::CADS::EMD_recursion_mode& rec_mode)
  {
    switch(rec_mode)
      {
      case SBL::CADS::EMD_no_recursion : out << "norec"; break;
      case SBL::CADS::EMD_coarse : out << "coarse"; break;
      case SBL::CADS::EMD_refined : out << "refined"; break;
      }
    return out;
  }
}//end namespace std

namespace SBL
{
  namespace CADS
  {

    
    
    /**
       \sbl_add_package_main_class{Earth_mover_distance,T_Earth_mover_distance_with_connectivity_constraints,
       Earth mover distance algorithm with connectivity constraints on the input data,

       \details 
       
       This algorithm uses a recursive strategy for solving the EMD
       problem while the input is defined with connectivity
       constraints. In particular\, the algorithm is parametrized by
       three parameters:

       \li algorithm type : regular (when updating the candidate edges
       during the algorithm\, all possible candidates are updated) or
       star (only candidates in the star of the selected source vertex
       are updated).

       \li edge selection strategy : minimal cost (when a candidate
       edge is selected for driving the flow\, the one with the
       smallest cost is selected) or first found (the first edge that
       satisfies the constraints for driving the flow is selected)

       \li recursion mode : coarse (the algorithm looks straight for
       the solution with the lowest cost\, with possibly an
       approximated answer) or refined (the algorithm finds the best
       solution out of all possible solutions\, with a much more
       expansive computation time).

       It is designed as a generic functor implementing
       the earth mover distance algorithm between two data
       structures. It is able to handle any type of data structure
       through the parameter VerticesAccessor that provides the base
       methods for traversing the set of points of the source and the
       demand. The distance between points of the source and the
       demand is also editable and is provided as a template
       parameter.

       \tparam VerticesAccessor Base data structure defining the types
       and accessors related to the input data structures that are
       required by this algorithm. See classes
       SBL::CADS::T_Earth_mover_distance_vertices_accessor_vector and
       SBL::CADS::T_Earth_mover_distance_vertices_accessor_graph for
       two examples of use\, one where the input data structures are
       simple containers of weighted points\, and the other one where
       the input data structures are graphs connecting those weighted
       points.

       \tparam DistanceFunctor Functor defining the number type used
       for representing the distance and returning a distance between
       two input points. By default\, the algorithm is instantiated
       with the class T_EMD_distance_default which returns a null
       distance for any pair of points.

       }
    */
    template<class VerticesAccessor, class DistanceFunctor = T_EMD_distance_default<VerticesAccessor> >
    class T_Earth_mover_distance_with_connectivity_constraints
    {
    public:
  
      typedef T_Earth_mover_distance_with_connectivity_constraints
      <VerticesAccessor, DistanceFunctor>                           Self;
  
      typedef typename VerticesAccessor::Vertices_container         Vertices_container;
      
      typedef  DistanceFunctor                                      Distance;
      
      typedef typename Distance::FT                                 FT_flow_cost;
      
      typedef typename VerticesAccessor::Vertex_rep                 Vertex_rep;

      typedef T_Earth_mover_distance_transportation_plan
      <Vertex_rep, FT_flow_cost>                                    Transportation_plan;

    private:
  
      typedef typename VerticesAccessor::Index_type                 Index_type;
      
      typedef typename VerticesAccessor::Vertices_iterator          Vertices_iterator;
      
      typedef typename VerticesAccessor::Adjacent_vertices_iterator Adjacent_vertices_iterator;
  
      typedef typename Transportation_plan::EMD_CC_stat_triple      EMD_CC_stat_triple;
      
      typedef typename VerticesAccessor::FT                         FT_mass;
      
      typedef std::map<Vertex_rep, FT_mass>                         Vertex_to_mass_map;

      typedef typename Vertex_to_mass_map::iterator                 Vertex_to_mass_map_iterator;
      
      typedef std::vector<std::vector<FT_flow_cost> >               Flows_matrix_type;
      
      typedef std::vector<std::vector<FT_flow_cost> >               Costs_matrix_type;
      
      typedef std::vector<std::vector<bool> >                       Booleans_matrix_type;
      
      typedef std::map<FT_flow_cost, double>                        Cost_to_percentage_map;
      
      typedef typename Cost_to_percentage_map::iterator             Cost_to_percentage_map_iterator;
      
      typedef std::map<FT_flow_cost, unsigned>                      Cost_to_num_map;
      
      typedef typename Cost_to_num_map::iterator                    Cost_to_num_map_iterator;

      //Attributes
      
    private:

      //Parameters
      
      static EMD_algorithm_type          s_algo_type;
      
      static EMD_edge_selection_strategy s_edge_selection_strategy;
      
      static EMD_recursion_mode          s_recursion_mode;

      static bool                        s_verbose;

      static std::ostream*               s_log;

      //Internal

      Distance                           m_dist;
            
      FT_flow_cost                       m_max_cost_boundary;//borneCoutMax;
            
      bool                               m_is_manual_max_cost;
      
      unsigned                           m_number_active_edges;

      //Source infos
      
      Vertex_rep                         m_source_vertex;//sommetSource;
      
      Vertex_to_mass_map                 m_source_masses;

      //Demand infos
      
      FT_mass                            m_demand_sum;//sommeDemandes;
      
      FT_mass                            m_theoretical_final_demand_sum;//sommeDemandesFinalTheorique;
      
      Vertex_rep                         m_demand_vertex;// sommetDemande;
      
      Vertex_to_mass_map                 m_demand_masses;

      //Matrices, Maps
      
      Flows_matrix_type                  m_flows;
      
      Booleans_matrix_type               m_booleans;
          
      Costs_matrix_type                  m_costs;
      
      std::vector<FT_flow_cost>          m_sigmas;
      
      Cost_to_percentage_map             m_max_cost_to_percentage_map; // 1: max cost; % of associated flow
      
      Cost_to_percentage_map             m_total_cost_to_percentage_map; // 1: total cost; % of associated flow
      
      Cost_to_num_map                    m_total_cost_to_num_of_edges_map; // 1: total cost; number of associated edges

      //Constructor
      
    public:
      
      T_Earth_mover_distance_with_connectivity_constraints(const Distance& dist = Distance());

      //Parameters
      
    public:

      static inline EMD_algorithm_type& get_algorithm_type(void);

      static inline void set_algorithm_type(EMD_algorithm_type algo_type);

      static inline EMD_edge_selection_strategy& get_edge_selection_strategy(void);

      static inline void set_edge_selection_strategy(EMD_edge_selection_strategy edge_selection_strategy);

      static inline EMD_recursion_mode& get_recursion_mode(void);

      static inline void set_recursion_mode(EMD_recursion_mode recursion_mode);

      static inline void set_verbose_mode(unsigned verbose);

      static inline void set_log(std::ostream& out);

      inline void set_max_cost(const FT_flow_cost& max_cost);

      //Functor
      
    public:

      inline Transportation_plan operator()(Vertices_container& source, Vertices_container& demand);
      
      //Internals
      
    private:
  
      FT_mass sum_values_on_vertices(Vertices_container& C); // internal function
  
      void init_graph_related_DS(Vertices_container& source, Vertices_container& demand, Transportation_plan& tplan, std::ostream& out, unsigned verbose);
      
      void compute_flow_unit_costs(Vertices_container& source, Vertices_container& demand);
      
      void initialize_internal_machinery(Vertices_container& source, Vertices_container& demand);
  
      // next edge which will receive flow
      void greedy_edge_selection_min_cost(Vertices_container& source, Vertices_container& demand);
      
      void greedy_edge_selection_first_found(Vertices_container& source, Vertices_container& demand);
  
      void updateBoolean_for_candidate_edges(Vertices_container& source, Vertices_container& demand);
      
      void updateBooleanStar_for_candidate_edges(Vertices_container& source, Vertices_container& demand);
  
      void _run_greedy(Vertices_container& source, Vertices_container& demand, Transportation_plan& tplan, FT_flow_cost cout_inf, FT_flow_cost cout_sup);
  
      Transportation_plan run_greedy_main(Vertices_container& source, Vertices_container& demand, std::ostream& out, unsigned verbose);

    };//end class T_Earth_mover_distance_with_connectivity_constraints
    
    //Implementation

    template<class VerticesAccessor, class DistanceFunctor>
    EMD_algorithm_type
    T_Earth_mover_distance_with_connectivity_constraints<VerticesAccessor, DistanceFunctor>::s_algo_type = EMD_regular;

    template<class VerticesAccessor, class DistanceFunctor>
    EMD_edge_selection_strategy 
    T_Earth_mover_distance_with_connectivity_constraints<VerticesAccessor, DistanceFunctor>::s_edge_selection_strategy = EMD_min_cost;

    template<class VerticesAccessor, class DistanceFunctor>
    EMD_recursion_mode
    T_Earth_mover_distance_with_connectivity_constraints<VerticesAccessor, DistanceFunctor>::s_recursion_mode = EMD_refined;

    template<class VerticesAccessor, class DistanceFunctor>
    bool
    T_Earth_mover_distance_with_connectivity_constraints<VerticesAccessor, DistanceFunctor>::s_verbose = false;
    
    template<class VerticesAccessor, class DistanceFunctor>
    std::ostream*
    T_Earth_mover_distance_with_connectivity_constraints<VerticesAccessor, DistanceFunctor>::s_log = &std::cout;
    
    template<class VerticesAccessor, class DistanceFunctor>
    T_Earth_mover_distance_with_connectivity_constraints<VerticesAccessor, DistanceFunctor>::
    T_Earth_mover_distance_with_connectivity_constraints(const Distance& dist)
      : m_dist(dist),
	m_max_cost_boundary(0),
	m_is_manual_max_cost(false),
	m_number_active_edges(0),
	m_source_vertex(),
	m_source_masses(),
	m_demand_sum(0),
	m_theoretical_final_demand_sum(0),
	m_demand_vertex(),
	m_demand_masses(),
	m_flows(),
	m_booleans(),
	m_costs(),
	m_sigmas(),
	m_max_cost_to_percentage_map(),
	m_total_cost_to_percentage_map(),
	m_total_cost_to_num_of_edges_map()
    {
    }

    template<class VerticesAccessor, class DistanceFunctor>
    EMD_algorithm_type&
    T_Earth_mover_distance_with_connectivity_constraints<VerticesAccessor, DistanceFunctor>::get_algorithm_type(void)
    {
      return Self::s_algo_type;
    }
    
    template<class VerticesAccessor, class DistanceFunctor>
    void
    T_Earth_mover_distance_with_connectivity_constraints<VerticesAccessor, DistanceFunctor>::set_algorithm_type(EMD_algorithm_type algo_type)
    {
      Self::s_algo_type = algo_type;
    }

    template<class VerticesAccessor, class DistanceFunctor>
    EMD_edge_selection_strategy&
    T_Earth_mover_distance_with_connectivity_constraints<VerticesAccessor, DistanceFunctor>::get_edge_selection_strategy(void)
    {
      return Self::s_edge_selection_strategy;
    }
    
    template<class VerticesAccessor, class DistanceFunctor>
    void
    T_Earth_mover_distance_with_connectivity_constraints<VerticesAccessor, DistanceFunctor>::set_edge_selection_strategy(EMD_edge_selection_strategy edge_selection_strategy)
    {
      Self::s_edge_selection_strategy = edge_selection_strategy;
    }

    template<class VerticesAccessor, class DistanceFunctor>
    EMD_recursion_mode&
    T_Earth_mover_distance_with_connectivity_constraints<VerticesAccessor, DistanceFunctor>::get_recursion_mode(void)
    {
      return Self::s_recursion_mode;
    }
    
    template<class VerticesAccessor, class DistanceFunctor>
    void
    T_Earth_mover_distance_with_connectivity_constraints<VerticesAccessor, DistanceFunctor>::set_recursion_mode(EMD_recursion_mode recursion_mode)
    {
      Self::s_recursion_mode = recursion_mode;
    }
    
    template<class VerticesAccessor, class DistanceFunctor>
    void
    T_Earth_mover_distance_with_connectivity_constraints<VerticesAccessor, DistanceFunctor>::
    set_verbose_mode(unsigned verbose)
    {
      if(verbose > 3)
	Self::s_verbose = 3;
      else
	Self::s_verbose = verbose;
    }
    
    template<class VerticesAccessor, class DistanceFunctor>
    void
    T_Earth_mover_distance_with_connectivity_constraints<VerticesAccessor, DistanceFunctor>::
    set_log(std::ostream& out)
    {
      Self::s_log = &out;
    }
    
    template<class VerticesAccessor, class DistanceFunctor>
    void
    T_Earth_mover_distance_with_connectivity_constraints<VerticesAccessor, DistanceFunctor>::        
    set_max_cost(const FT_flow_cost& max_cost)
    {
      this->m_is_manual_max_cost = true;
      this->m_max_cost_boundary = max_cost;
    }
    
    // next edge which will receive flow
    template<class VerticesAccessor, class DistanceFunctor>
    void
    T_Earth_mover_distance_with_connectivity_constraints<VerticesAccessor, DistanceFunctor>::
    greedy_edge_selection_min_cost(Vertices_container& source, Vertices_container& demand)
    {
      int auMoinsUnCandidat = 0;
      
      FT_flow_cost coutCourant = this->m_max_cost_boundary;
      for(Vertices_iterator it_s = VerticesAccessor::vertices_begin(source);
	  it_s != VerticesAccessor::vertices_end(source); it_s++)
	{
	  Vertex_rep v_s = *it_s;
	  Index_type i = VerticesAccessor::get_index(source, v_s);

	  for(Vertices_iterator it_d = VerticesAccessor::vertices_begin(demand);
	      it_d != VerticesAccessor::vertices_end(demand); it_d++)
	    {

	      Vertex_rep v_d = *it_d;
	      Index_type j = VerticesAccessor::get_index(demand, v_d);
	  
	      if(this->m_booleans[i][j] == 1 && this->m_costs[i][j] < coutCourant &&
		 this->m_source_masses[v_s] > 0 && this->m_demand_masses[v_d] > 0)
		{
		  auMoinsUnCandidat = 1;
		  this->m_source_vertex = v_s;
		  this->m_demand_vertex = v_d;
		  coutCourant = this->m_costs[i][j];
		}
	    }
	}
      if(auMoinsUnCandidat == 0)
	this->m_demand_sum = 0;
    }


    // next edge which will receive flow
    template<class VerticesAccessor, class DistanceFunctor>
    void T_Earth_mover_distance_with_connectivity_constraints<VerticesAccessor, DistanceFunctor>::
    greedy_edge_selection_first_found(Vertices_container& source, Vertices_container& demand)
    {
      int auMoinsUnCandidat = 0;
      FT_flow_cost coutCourant = this->m_max_cost_boundary;
  
      for(Vertices_iterator it_s = VerticesAccessor::vertices_begin(source);
	  it_s != VerticesAccessor::vertices_end(source) && auMoinsUnCandidat == 0 ; it_s++)
	{
	  Vertex_rep v_s = *it_s;
	  Index_type i = VerticesAccessor::get_index(source, v_s);

	  for(Vertices_iterator it_d = VerticesAccessor::vertices_begin(demand);
	      it_d != VerticesAccessor::vertices_end(demand) && auMoinsUnCandidat == 0 ; it_d++)
	    {

	      Vertex_rep v_d = *it_d;
	      Index_type j = VerticesAccessor::get_index(demand, v_d);


	      if(this->m_booleans[i][j] == 1 && this->m_costs[i][j] < coutCourant &&
		 this->m_source_masses[v_s] > 0 && this->m_demand_masses[v_d] > 0)
		{
		  auMoinsUnCandidat = 1;
		  this->m_source_vertex = v_s;
		  this->m_demand_vertex = v_d;
		  coutCourant = this->m_costs[i][j];
		}
	    }
	}
      if(auMoinsUnCandidat == 0)
	this->m_demand_sum = 0;

    }


    template<class VerticesAccessor, class DistanceFunctor>
    typename T_Earth_mover_distance_with_connectivity_constraints<VerticesAccessor, DistanceFunctor>::Transportation_plan
    T_Earth_mover_distance_with_connectivity_constraints<VerticesAccessor, DistanceFunctor>::
    operator()(Vertices_container& source, Vertices_container& demand)
    {
      for(Vertices_iterator it = VerticesAccessor::vertices_begin(source);
	  it != VerticesAccessor::vertices_end(source); it++)
	this->m_source_masses.insert(std::make_pair(*it,  VerticesAccessor::get_mass(source, *it)));

      for(Vertices_iterator it = VerticesAccessor::vertices_begin(demand);
	  it != VerticesAccessor::vertices_end(demand); it++)
	this->m_demand_masses.insert(std::make_pair(*it,  VerticesAccessor::get_mass(demand, *it)));
      
	  
      return this->run_greedy_main(source, demand, *Self::s_log, Self::s_verbose);
    }
  

    template<class VerticesAccessor, class DistanceFunctor>
    typename T_Earth_mover_distance_with_connectivity_constraints<VerticesAccessor, DistanceFunctor>::Transportation_plan
    T_Earth_mover_distance_with_connectivity_constraints<VerticesAccessor, DistanceFunctor>::
    run_greedy_main(Vertices_container& source, Vertices_container& demand, std::ostream& out, unsigned verbose)
    {
      Transportation_plan tplan;
  
      // Summarize of results
      if(verbose % 2 == 1)
	out << boost::format("\n+++Running algo %s with edge selection %s\n\n")
	  % ((Self::s_algo_type==EMD_regular)?"regular":"star") % ((Self::s_edge_selection_strategy==EMD_min_cost)?"min cost":"first edge");

      //this->init_static_masses(); //useless since the weight of the inisital vertices do not change
      this->init_graph_related_DS(source, demand, tplan, out, verbose);
  
      this->compute_flow_unit_costs(source, demand);
  
      this->initialize_internal_machinery(source, demand);

      // Clear the maps 
      this->m_max_cost_to_percentage_map.clear();
      this->m_total_cost_to_percentage_map.clear();
      this->m_total_cost_to_num_of_edges_map.clear();
  
      if(verbose % 2 == 1)
	out << "Running greedy_main...\n";

      this->_run_greedy(source, demand, tplan, 0, 0);
      this->_run_greedy(source, demand, tplan, this->m_max_cost_boundary, this->m_max_cost_boundary);
      this->_run_greedy(source, demand, tplan, 0, this->m_max_cost_boundary);

      FT_flow_cost flotMaxAvant = 0;
      Cost_to_percentage_map_iterator
	it_flows_begin = this->m_total_cost_to_percentage_map.begin(), 
	it_flows_end = this->m_total_cost_to_percentage_map.end();
      
      Cost_to_num_map_iterator  it_edges = this->m_total_cost_to_num_of_edges_map.begin();
      for(; it_flows_begin != it_flows_end; it_flows_begin++, it_edges++){
	FT_flow_cost key = it_flows_begin->first;
	FT_flow_cost value_flows = it_flows_begin->second;
	int num_edges = it_edges->second;
	if(value_flows > flotMaxAvant) {
	  if(verbose % 2 == 1)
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
  
      FT_mass s = 0;
      for(Vertices_iterator it = VerticesAccessor::vertices_begin(C); it != VerticesAccessor::vertices_end(C); it++)
	s += VerticesAccessor::get_mass(C, *it);
  
      return s;
    }

    template<class VerticesAccessor, class DistanceFunctor>
    void
    T_Earth_mover_distance_with_connectivity_constraints<VerticesAccessor, DistanceFunctor>::
    init_graph_related_DS(Vertices_container& source, Vertices_container& demand, Transportation_plan& tplan, std::ostream& out, unsigned verbose)
    {

      this->m_theoretical_final_demand_sum = this->sum_values_on_vertices(demand);
      FT_mass total_source = this->sum_values_on_vertices(source);
      FT_mass total_demand = this->m_theoretical_final_demand_sum;
      tplan.set_total_source_flow(total_source);
      tplan.set_total_demand_flow(total_demand);
      if(verbose % 2 == 1)
	{
	  
	  out << boost::format("g_source: nb of vertices = %d and nb of edges = %d\n") % VerticesAccessor::get_number_of_vertices(source) % VerticesAccessor::get_number_of_edges(source);
	  out << boost::format("Total production = %.2f\n") % total_source;
	  out << boost::format("g_demand: nb of vertices = %d and nb of edges = %d\n") % VerticesAccessor::get_number_of_vertices(demand) % VerticesAccessor::get_number_of_edges(demand);
	  out << boost::format("Total demand = %.2f\n") % total_demand;
	}

      // Initialization of (unitary) costs and m_max_cost_boundary
      if(!this->m_is_manual_max_cost)
	this->m_max_cost_boundary = 1;

      unsigned int size_s = VerticesAccessor::get_number_of_vertices(source);
      unsigned int size_d = VerticesAccessor::get_number_of_vertices(demand);  
  
      // Initialization of the flows and demands matrices
      this->m_costs.resize(size_s);
      this->m_flows.resize(size_s);
      this->m_sigmas.resize(size_s);
      this->m_booleans.resize(size_s);
  
      // Initialization of the two matrices, on a per-row basis, and the vector of sigmas
      for(std::size_t i=0; i < size_s; i++)
	{
	  this->m_costs[i].resize(size_d, 1);
	  this->m_flows[i].resize(size_d, 0);
	  this->m_sigmas[i] = 0;
	  this->m_booleans[i].resize(size_d, true);
	}
    }

    template<class VerticesAccessor, class DistanceFunctor>
    void
    T_Earth_mover_distance_with_connectivity_constraints<VerticesAccessor, DistanceFunctor>::
    compute_flow_unit_costs(Vertices_container& source, Vertices_container& demand)
    {
      Vertex_rep v_s, v_d; // source and demand
  
      for(Vertices_iterator sib = VerticesAccessor::vertices_begin(source);
	  sib != VerticesAccessor::vertices_end(source); sib++)
	{
	  v_s = *sib;
      
	  for(Vertices_iterator dib =  VerticesAccessor::vertices_begin(demand);
	      dib != VerticesAccessor::vertices_end(demand); dib++)
	    {
	      v_d = *dib;
	  
	      FT_flow_cost d = this->m_dist(VerticesAccessor::get_value(source, v_s),
					    VerticesAccessor::get_value(demand, v_d));

	      this->m_costs[VerticesAccessor::get_index(source, v_s)][VerticesAccessor::get_index(demand, v_d)] = d;
      
	      if(!this->m_is_manual_max_cost)
		if(d > this->m_max_cost_boundary)
		  this->m_max_cost_boundary = d;
	    }
	}
      
      FT_mass total_demand = this->m_theoretical_final_demand_sum;
      if(!this->m_is_manual_max_cost)
	this->m_max_cost_boundary *= total_demand;
    }

    template<class VerticesAccessor, class DistanceFunctor>
    void
    T_Earth_mover_distance_with_connectivity_constraints<VerticesAccessor, DistanceFunctor>::
    initialize_internal_machinery(Vertices_container& source, Vertices_container& demand)
    {  
      for(Vertex_to_mass_map_iterator it = this->m_source_masses.begin();
	  it != this->m_source_masses.end(); it++)
	it->second = VerticesAccessor::get_mass(source, it->first);
      for(Vertex_to_mass_map_iterator it = this->m_demand_masses.begin();
	  it != this->m_demand_masses.end(); it++)
	it->second = VerticesAccessor::get_mass(demand, it->first);
  
      this->m_demand_sum = this->m_theoretical_final_demand_sum;
      this->m_number_active_edges = 0;
  
      unsigned int size_s = VerticesAccessor::get_number_of_vertices(source);
      unsigned int size_d = VerticesAccessor::get_number_of_vertices(demand);
      for(std::size_t i = 0 ; i < size_s ; i++)
	for(std::size_t j = 0 ; j < size_d ; j++)
	  {
	    this->m_flows[i][j] = 0;
	    this->m_sigmas[i] = 0;
	    this->m_booleans[i][j] = true;
	  }  
    }

    template<class VerticesAccessor, class DistanceFunctor>
    void
    T_Earth_mover_distance_with_connectivity_constraints<VerticesAccessor, DistanceFunctor>::
    updateBooleanStar_for_candidate_edges(Vertices_container& source, Vertices_container& demand)
    {
      Vertex_rep v_s, v_d;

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
		this->m_booleans[i][j] = 0;
	    }
	}
    }

    template<class VerticesAccessor, class DistanceFunctor>
    void
    T_Earth_mover_distance_with_connectivity_constraints<VerticesAccessor, DistanceFunctor>::
    updateBoolean_for_candidate_edges(Vertices_container& source, Vertices_container& demand)
    {
      Vertex_rep v_s, v_d, v_ss, v_dd;
      if(this->m_sigmas[VerticesAccessor::get_index(source, this->m_source_vertex)] - this->m_flows[VerticesAccessor::get_index(source, this->m_source_vertex)][VerticesAccessor::get_index(demand, this->m_demand_vertex)] == 0)
	{
	  for(Vertices_iterator it_d = VerticesAccessor::vertices_begin(demand);
	      it_d != VerticesAccessor::vertices_end(demand); it_d++)
	    {
	      v_d = *it_d;
	      Index_type j = VerticesAccessor::get_index(demand, v_d);
	      this->m_booleans[VerticesAccessor::get_index(source, this->m_source_vertex)][j] = 0;
	    }
      
	  for(Adjacent_vertices_iterator it_vd = VerticesAccessor::vertices_begin(demand, this->m_demand_vertex);
	      it_vd != VerticesAccessor::vertices_end(demand, this->m_demand_vertex); it_vd++)
	    {
	      v_d = *it_vd;
	      Index_type j = VerticesAccessor::get_index(demand, v_d);
	      this->m_booleans[VerticesAccessor::get_index(source, this->m_source_vertex)][j] = 1;
	    }
    
	  for(Adjacent_vertices_iterator it_vs = VerticesAccessor::vertices_begin(source, this->m_source_vertex);
	      it_vs != VerticesAccessor::vertices_end(source, this->m_source_vertex); it_vs++)
	    {
	      v_s = *it_vs;
	      Index_type i = VerticesAccessor::get_index(source, v_s);
	      if(this->m_sigmas[i] == 0)
		{
		  for(Vertices_iterator it_d_2 = VerticesAccessor::vertices_begin(demand);
		      it_d_2 != VerticesAccessor::vertices_end(demand); it_d_2++)
		    {
		      v_d = *it_d_2;
		      Index_type j = VerticesAccessor::get_index(demand, v_d);
		      bool pasVoisinDeSommetDemande = true;
		      for(Adjacent_vertices_iterator it_vd_2 = VerticesAccessor::vertices_begin(demand, this->m_demand_vertex);
			  it_vd_2 != VerticesAccessor::vertices_end(demand, this->m_demand_vertex); it_vd_2++)
			{
			  v_dd = *it_vd_2;
			  Index_type jj = VerticesAccessor::get_index(demand, v_dd);
			  if(j == jj)
			    pasVoisinDeSommetDemande = false;
		  
			}
		  
		      if(j == VerticesAccessor::get_index(demand, this->m_demand_vertex))
			pasVoisinDeSommetDemande = false;
		      if(pasVoisinDeSommetDemande)
			this->m_booleans[i][j] = 0;
		
		    }
		}
	    }
	}
      else
	{
	  for(Adjacent_vertices_iterator it_vd_3 = VerticesAccessor::vertices_begin(demand, this->m_demand_vertex);
	      it_vd_3 != VerticesAccessor::vertices_end(demand, this->m_demand_vertex); it_vd_3++)
	    {
	      v_d = *it_vd_3;
	      Index_type j = VerticesAccessor::get_index(demand, v_d);
	      this->m_booleans[VerticesAccessor::get_index(source, this->m_source_vertex)][j] = 1;
	    }

    
	  for(Adjacent_vertices_iterator it_vs_2 = VerticesAccessor::vertices_begin(source, this->m_source_vertex);
	      it_vs_2 != VerticesAccessor::vertices_end(source, this->m_source_vertex); it_vs_2++)
	    {
	      v_s = *it_vs_2;
	      Index_type i = VerticesAccessor::get_index(source, v_s);
	      if(this->m_sigmas[i] == 0)
		{
	      
		  for(Adjacent_vertices_iterator it_vd_4 = VerticesAccessor::vertices_begin(demand, this->m_demand_vertex);
		      it_vd_4 != VerticesAccessor::vertices_end(demand, this->m_demand_vertex); it_vd_4++)
		    {
		      v_d = *it_vd_4;
		      Index_type j = VerticesAccessor::get_index(demand, v_d);
		  
		      if(this->m_booleans[i][j] == 0)
			{
			  this->m_booleans[i][j] = 1;
    
			  for(Adjacent_vertices_iterator it_vs_3 = VerticesAccessor::vertices_begin(source, v_s);
			      it_vs_3 != VerticesAccessor::vertices_end(source, v_s); it_vs_3++)
			    {
			      v_ss = *it_vs_3;
			      Index_type k = VerticesAccessor::get_index(source, v_ss);
			      if(this->m_sigmas[k] > 0 && this->m_booleans[k][j] == 0)
				this->m_booleans[i][j] = 0;
			    }//end for adjacent vertices of v_s
			}//end if m_booleans (i,j) == 0
		    }//end for adjacent vertices of selected vertex of demand
		}//end if sigma of i is 0
	    }//end for adjacent vertices of selected vertex of source
	}//end else this->m_sigmas[VerticesAccessor::get_index(source, this->m_source_vertex)] - this->m_flows[VerticesAccessor::get_index(source, this->m_source_vertex)][VerticesAccessor::get_index(demand, this->m_demand_vertex)] == 0
    }


    //run_greedy(bool star, int edge_selection_version, FT_flow_cost cout_inf, FT_flow_cost cout_sup) {
    template<class VerticesAccessor, class DistanceFunctor>
    void
    T_Earth_mover_distance_with_connectivity_constraints<VerticesAccessor, DistanceFunctor>::
    _run_greedy(Vertices_container& source, Vertices_container& demand, Transportation_plan& tplan, FT_flow_cost cout_inf, FT_flow_cost cout_sup)
    {  
      //PATCH: if the cout inf is larger than cout sup, it is approximation error: do nothing
      if(cout_sup < cout_inf)
	return;

      FT_flow_cost flotTotal = 0;
      FT_flow_cost coutTotal = 0;
      FT_flow_cost coutMax = (cout_inf + cout_sup)/2.0;

      this->initialize_internal_machinery(source, demand);

      //WARNING: I comment out this condition since it forbids to run the
      //two first calls of _run_greedy with cout_inf = cout_sup = 0 and
      //cout_inf = cout_sup = BorneCoutMax. With the next condition, it
      //happens that the two vertices with the maximal mass cannot be
      //compared because their cost is just over coutMax, that was at most
      //BorneCoutMax / 2

      // if(cout_inf < coutMax && coutMax < cout_sup) {


      while(this->m_demand_sum > 0 && coutTotal <= coutMax)
	{
	  // version of the edge selection algorithm
	  //NB: sets m_source_index/m_source_vertex, and m_demand_index/m_demand_vertex
	  if(Self::s_edge_selection_strategy == EMD_min_cost)
	    this->greedy_edge_selection_min_cost(source, demand);
	  else
	    this->greedy_edge_selection_first_found(source, demand);

	  FT_flow_cost valeurFlotIndiceSource = this->m_source_masses[this->m_source_vertex];
	  FT_flow_cost valeurFlotIndiceDemande = this->m_demand_masses[this->m_demand_vertex];
    
	  if(this->m_demand_sum > 0 && coutTotal + std::min(valeurFlotIndiceSource, valeurFlotIndiceDemande) * this->m_costs[VerticesAccessor::get_index(source, this->m_source_vertex)][VerticesAccessor::get_index(demand, this->m_demand_vertex)] <= coutMax)
	    {
	      this->m_demand_sum -= std::min(valeurFlotIndiceSource, valeurFlotIndiceDemande);
	      if(this->m_flows[VerticesAccessor::get_index(source, this->m_source_vertex)][VerticesAccessor::get_index(demand, this->m_demand_vertex)] <= 0) 
		this->m_number_active_edges++;
	
	      //xfc: move into Transportation_plan?
	      this->m_flows[VerticesAccessor::get_index(source, this->m_source_vertex)][VerticesAccessor::get_index(demand, this->m_demand_vertex)] += std::min(valeurFlotIndiceSource, valeurFlotIndiceDemande);
	
	      tplan.record_for_edge(VerticesAccessor::get_index(source, this->m_source_vertex), VerticesAccessor::get_index(demand, this->m_demand_vertex), 	
				    this->m_flows[VerticesAccessor::get_index(source, this->m_source_vertex)][VerticesAccessor::get_index(demand, this->m_demand_vertex)], 
				    this->m_costs[VerticesAccessor::get_index(source, this->m_source_vertex)][VerticesAccessor::get_index(demand, this->m_demand_vertex)]);
	
	      this->m_source_masses[this->m_source_vertex] = std::max(valeurFlotIndiceSource-valeurFlotIndiceDemande, 0.);
	      this->m_demand_masses[this->m_demand_vertex] = std::max(valeurFlotIndiceDemande - valeurFlotIndiceSource, 0.);
	
	      this->m_sigmas[VerticesAccessor::get_index(source, this->m_source_vertex)] += std::min(valeurFlotIndiceSource, valeurFlotIndiceDemande);
	      this->updateBoolean_for_candidate_edges(source, demand);
	      if(Self::s_algo_type == EMD_star)
		this->updateBooleanStar_for_candidate_edges(source, demand); // if star variant of the algorithm
     
	      flotTotal += std::min(valeurFlotIndiceSource, valeurFlotIndiceDemande);
	      coutTotal += std::min(valeurFlotIndiceSource, valeurFlotIndiceDemande) * this->m_costs[VerticesAccessor::get_index(source, this->m_source_vertex)][VerticesAccessor::get_index(demand, this->m_demand_vertex)];
	    } 
	  else
	    this->m_demand_sum = 0;
	  
	}//while m_demand_sum>0 and coutTotal<=coutMax

  
      // this->m_max_cost_to_percentage_map[coutMax] = (100.*flotTotal)/this->m_theoretical_final_demand_sum;
      // this->m_total_cost_to_percentage_map[coutTotal] = (100.*flotTotal)/this->m_theoretical_final_demand_sum;
      this->m_max_cost_to_percentage_map[coutMax] = flotTotal;
      this->m_total_cost_to_percentage_map[coutTotal] = flotTotal;
      this->m_total_cost_to_num_of_edges_map[coutTotal] = this->m_number_active_edges;
      
      if(Self::s_recursion_mode == EMD_no_recursion)
	return;
    
      //if cout_sup is not larger than cout_inf, we stop the recursion
      if(cout_sup <= cout_inf)
	return;
      //if coutMax is out of bound, it is approximation error, so stop the recursion
      if(coutMax <= cout_inf || cout_sup <= coutMax)
	return;

      // recursive calls
      if(this->m_max_cost_to_percentage_map[coutMax] > this->m_max_cost_to_percentage_map[cout_inf]) 
	this->_run_greedy(source, demand, tplan, cout_inf,coutMax);
  
      if(this->m_max_cost_to_percentage_map[coutMax] < this->m_max_cost_to_percentage_map[cout_sup]) 
	if(Self::s_recursion_mode == EMD_refined)
	  this->_run_greedy(source, demand, tplan, coutMax, cout_sup);
  
    }

  }//end namespace CADS

}//end namespace SBL


#endif
