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
#ifndef  _SBL_CADS_EARTH_MOVER_DISTANCE_HPP_
#define  _SBL_CADS_EARTH_MOVER_DISTANCE_HPP_

/**
   \file Earth_mover_distance.hpp

   \brief EMD algorithm

   \author Frederic Cazals and Dorian Mazauric
*/


#include <string>
#include <iostream>
#include <list>
#include <vector>
#include <numeric>
#include <algorithm>

#include <fstream>
#include <iostream>

#include <boost/format.hpp>
#include <boost/regex.hpp>

#include <boost/archive/xml_oarchive.hpp>
#include <boost/archive/xml_iarchive.hpp>


// CGAL's solver
#include <CGAL/basic.h>
#include <CGAL/QP_models.h>
#include <CGAL/QP_functions.h>


// boost machinery to handle the result by lp_solve
// http://www.boost.org/doc/libs/1_33_1/libs/regex/doc/regex_split.html
#include <boost/algorithm/string.hpp>
#include <boost/regex.hpp>
#include <boost/lexical_cast.hpp>

#ifndef _SBL_CADS_EARTH_MOVER_DISTANCE_TRANSPORTATION_PLAN_HPP_
#include <SBL/CADS/Earth_mover_distance_transportation_plan.hpp>
#endif

// choose exact integral type
#ifdef CGAL_USE_GMP
#include <CGAL/Gmpz.h>
#else
#include <CGAL/MP_Float.h>
#endif

namespace SBL
{
  namespace CADS
  {  
    
    //List of classes
    template<class VerticesAccessor> class T_EMD_distance_default;
    template<class VerticesAccessor, class DistanceFunctor> class T_Earth_mover_distance;
    
    /**
       \sbl_add_package_internal_class{Earth_mover_distance,

       \class T_EMD_distance_default

       \brief Default distance used by the EMD algorithm returning always the null distance.

       \details 

       \tparam VerticesAccessor Base data structure defining the types
       and accessors related to the input data structures that are
       required by this algorithm. See classes
       SBL::CADS::T_Earth_mover_distance_vertices_accessor_vector and
       SBL::CADS::T_Earth_mover_distance_vertices_accessor_graph for
       two examples of use\, one where the input data structures are
       simple containers of weighted points\, and the other one where
       the input data structures are graphs connecting those weighted
       points.
       }
    */
    template<class VerticesAccessor>
    class T_EMD_distance_default
    {
    public:
      typedef typename VerticesAccessor::FT FT;
      typedef typename VerticesAccessor::Vertex_value Point;
      inline FT operator()(const Point& p, const Point& q)const{return 0;}
    };//end class T_EMD_distance_default
    
    
    
    /**
       \sbl_add_package_main_class{Earth_mover_distance,T_Earth_mover_distance,
       Earth mover distance algorithm using lp_solve software for solving linear program problems,

       \details 
       
       It is designed as a generic functor implementing the earth
       mover distance algorithm between two data structures. It is
       able to handle any type of data structure through the parameter
       VerticesAccessor that provides the base methods for traversing
       the set of points of the source and the demand. The distance
       between points of the source and the demand is also editable
       and is provided as a template parameter.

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
    class T_Earth_mover_distance
    {

      //Types
      
    public:
  
      typedef T_Earth_mover_distance
      <VerticesAccessor, DistanceFunctor>                          Self;
      
      // Description of vertices
      typedef VerticesAccessor                                     Vertices_accessor;
  
      typedef typename VerticesAccessor::Vertices_container        Vertices_container;
      
      typedef  DistanceFunctor                                     Distance;
  
      typedef typename VerticesAccessor::Vertex_rep                Vertex_rep;
  
      typedef typename Distance::FT                                FT_flow_cost;

      typedef T_Earth_mover_distance_transportation_plan
      <Vertex_rep, FT_flow_cost>                                   Transportation_plan;

    private:
  
      typedef typename VerticesAccessor::FT                        FT_mass;
  
      typedef typename VerticesAccessor::Index_type                Index_type;
  
      typedef typename VerticesAccessor::Vertex_value              Vertex_value;
  
      typedef typename VerticesAccessor::Vertices_iterator         Vertices_iterator;
  
      typedef typename Transportation_plan::EMD_CC_stat_triple     EMD_CC_stat_triple;

// choose exact integral type
#ifdef CGAL_USE_GMP
      typedef CGAL::Gmpz                                           ET;
#else
      typedef CGAL::MP_Float                                       ET;
#endif
  
      // program and solution types
      typedef CGAL::Quadratic_program_from_mps<int>                Program;

      typedef CGAL::Quadratic_program_solution<ET>                 Solution;
  
      typedef CGAL::Quotient<ET>                                   Iterator_Solution;

      typedef std::map<Vertex_rep, FT_mass>                        Vertex_to_corrected_mass_map;

      //Attributes
      
    private:

      //Parameters

      static bool           s_verbose;

      static std::ostream*  s_log;

      //Internal

      Distance              m_dist;

      //Constructor
  
    public:
      
      inline T_Earth_mover_distance(const Distance& dist = Distance());

      //Parameters
      
    public:

      static inline void set_verbose_mode(unsigned verbose);

      static inline void set_log(std::ostream& out);

      //Functor
      
    public:

      inline Transportation_plan operator()(Vertices_container& source, Vertices_container& demand, const std::string& filename_prefix = "linear_program_solver")const;

      //Internal

    private:
      
      // http://en.wikipedia.org/wiki/MPS_%28format%29  : MPS file format for LP
      //void set_LP(std::list<Vertices_info>& source, std::list<Vertices_info>& demand);
      // void compute_flow_unit_costs();
      // void dump_LP_into_MPS_file(std::string ofname, FT_flow_cost reference_flow, std::ostream& out_stats, unsigned verbose);
      inline void dump_LP_into_MPS_file(Vertices_container& source, Vertices_container& demand, Transportation_plan& tplan, const std::string& ofname, std::ostream& out_stats, unsigned verbose)const;
      
      inline void solve_LP(Vertices_container& source, Vertices_container& demand, const std::string& mps_fname, std::ostream& out_stats, unsigned verbose)const;
      
      inline void process_with_lp_solve(Vertices_container& source, Vertices_container& demand, Transportation_plan& tplan, const std::string& ifname, std::ostream& out_stats, unsigned verbose)const;
      
    };//end class T_Earth_mover_distance

    //Implementation

    template<class VerticesAccessor, class DistanceFunctor>
    bool
    T_Earth_mover_distance<VerticesAccessor, DistanceFunctor>::s_verbose = false;
    
    template<class VerticesAccessor, class DistanceFunctor>
    std::ostream*
    T_Earth_mover_distance<VerticesAccessor, DistanceFunctor>::s_log = &std::cout;

    template<class VerticesAccessor, class DistanceFunctor>
    T_Earth_mover_distance<VerticesAccessor, DistanceFunctor>::
    T_Earth_mover_distance(const Distance& dist)
      : m_dist(dist)
    {
    }
    
    template<class VerticesAccessor, class DistanceFunctor>
    void
    T_Earth_mover_distance<VerticesAccessor, DistanceFunctor>::
    set_verbose_mode(unsigned verbose)
    {
      if(verbose > 3)
	Self::s_verbose = 3;
      else
	Self::s_verbose = verbose;
    }
    
    template<class VerticesAccessor, class DistanceFunctor>
    void
    T_Earth_mover_distance<VerticesAccessor, DistanceFunctor>::
    set_log(std::ostream& out)
    {
      Self::s_log = &out;
    }

    template<class VerticesAccessor, class DistanceFunctor>
    typename T_Earth_mover_distance<VerticesAccessor, DistanceFunctor>::Transportation_plan
    T_Earth_mover_distance<VerticesAccessor, DistanceFunctor>::
    operator()(Vertices_container& source, Vertices_container& demand, const std::string& filename_prefix)const
    {
      Transportation_plan tplan;
      this->dump_LP_into_MPS_file(source, demand, tplan, filename_prefix + "_input.mps", *Self::s_log, Self::s_verbose);
      this->process_with_lp_solve(source, demand, tplan, filename_prefix + "_input.mps", *Self::s_log, Self::s_verbose);
      return tplan;
    }
    
    //i===============================================================================
    // NB: the source and demand nodes are identified by their indices
    template<class VerticesAccessor, class DistanceFunctor>
    void T_Earth_mover_distance<VerticesAccessor,DistanceFunctor>::
    // dump_LP_into_MPS_file(std::string ofname, FT_flow_cost reference_flow, std::ostream& out_stats = std::cout, unsigned verbose = 0)
    dump_LP_into_MPS_file(Vertices_container& source, Vertices_container& demand, Transportation_plan& tplan,
			  const std::string& ofname, std::ostream& out_stats, unsigned verbose)const
    {
      Vertex_to_corrected_mass_map v2mass;
      Vertices_iterator   sib, sie, dib, die; // iterator on the vertices of the source and demand
      double cumulative_mass_source = 0;
      double cumulative_mass_demand = 0;

      sib =  Vertices_accessor::vertices_begin(source),
	sie = Vertices_accessor::vertices_end(source);
  
      for( ; sib != sie; sib++)
	cumulative_mass_source += Vertices_accessor::get_mass(source, *sib);
  
      dib =  Vertices_accessor::vertices_begin(demand),
	die = Vertices_accessor::vertices_end(demand);
  
      for( ; dib != die; dib++)
	cumulative_mass_demand+= Vertices_accessor::get_mass(demand, *dib);

      tplan.set_total_source_flow(cumulative_mass_source);
      tplan.set_total_demand_flow(cumulative_mass_demand);
      //TODO:

      //This epsilon correction is not anymore used since source can be
      //lower than demand However, do we keep the epsilon correction in
      //cases of precision errors ? (e.g, demand should be equal to
      //source, but errors give source < demand)

      double epsilon = 0;
      if(cumulative_mass_source < cumulative_mass_demand)
	epsilon = 2*(cumulative_mass_demand - cumulative_mass_source) / Vertices_accessor::get_number_of_vertices(source);
      
      sib =  Vertices_accessor::vertices_begin(source),
	sie = Vertices_accessor::vertices_end(source);
      for( ; sib != sie; sib++)
	v2mass[*sib] =  Vertices_accessor::get_mass(source, *sib) + epsilon;
	
      if(verbose % 2 == 1)
	{
	  out_stats << std::setprecision(20);
	  out_stats << "cumulative mass source: " << cumulative_mass_source << std::endl;
	  out_stats << "cumulative mass demand: " << cumulative_mass_demand<< std::endl;
	}

      //compute the volume of sources and demands: if sources is greater
      //or equal to demands, use simplest version; otherwise use general
      //LP.
      bool is_source_geq_demand = !(cumulative_mass_source < cumulative_mass_demand);
      // if(reference_flow > 0) {
      //   is_source_geq_demand = false;
      // }
      FT_flow_cost lower_bound_parameter = std::min(cumulative_mass_source, cumulative_mass_demand);
      // FT_flow_cost upper_bound_parameter = reference_flow + 1.0;

      if(verbose % 2 == 1)
	out_stats << "STEP: dumping the mps file for the LP i.e. " << ofname << "\n\n";
  
      Vertex_rep v_s, v_d; // source and demand
      std::ofstream out(ofname.c_str());

      out << "NAME TESTPROB" << "\n";

      // MPS section: objective and types for constraints
      //ii-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=
      out << "ROWS" << "\n";
      out << " N COST" << "\n";
  
      // source nodes: inequality for each vertex
      sib =  Vertices_accessor::vertices_begin(source),
	sie = Vertices_accessor::vertices_end(source);
      for(; sib != sie; sib++)
	{
	  v_s = *sib;
	  int i = Vertices_accessor::get_index(source, v_s);
	  std::string def_bound_production_constraints = boost::str(boost::format(" L LIM%d") % i);
	  out << def_bound_production_constraints << "\n";
	}
  
      dib =  Vertices_accessor::vertices_begin(demand),
	die = Vertices_accessor::vertices_end(demand);
      for( ; dib != die; dib++)
	{
	  v_d = *dib;
	  int j = Vertices_accessor::get_index(demand, v_d);
	  if(is_source_geq_demand)
	    {
	      // demand nodes: equality for each vertex
	      std::string def_bound_demand_constraints = boost::str(boost::format(" E EQN%d") % j);
	      out << def_bound_demand_constraints << "\n";
	    }
	  else
	    {
	      // demand nodes: inequality for each vertex
	      std::string def_bound_demand_constraints = boost::str(boost::format(" L LIMB%d") % j);
	      out << def_bound_demand_constraints << "\n";
	    }
	}

      if(!is_source_geq_demand)
	{
	  std::string def_global_lower_bound = boost::str(boost::format(" G LIMC1"));
	  out << def_global_lower_bound << "\n";
	  // std::string def_global_upper_bound = boost::str(boost::format(" L LIMD1"));
	  // out << def_global_upper_bound << "\n";
	}

      // MPS section: linear terms (objective, constraints)
      //ii-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=
      out << "COLUMNS" << "\n";

      // flow: compute the unit cost for each edge of the bipartite graph;  plug these values
      //  in the functional and the constraints
      sib = Vertices_accessor::vertices_begin(source),
	sie = Vertices_accessor::vertices_end(source);
  
      for(; sib != sie; sib++)
	{
	  v_s = *sib;
	  int i = Vertices_accessor::get_index(source, v_s);

	  dib =  Vertices_accessor::vertices_begin(demand),
	    die = Vertices_accessor::vertices_end(demand);
	  for(; dib != die; dib++)
	    {
	      v_d = *dib;
	      int j = Vertices_accessor::get_index(demand, v_d);

	      // FT_flow_cost c = Distance() ( g_source[*sib], g_demand[*dib] );
	      FT_flow_cost c = this->m_dist(Vertices_accessor::get_value(source, *sib),
					    Vertices_accessor::get_value(demand, *dib));
      
	      // functional
	      std::string var_cost = boost::str(boost::format(" source_%d_demand_%d COST %.20f") % i % j % c);
	      out << var_cost << "\n";
      
	      // constraint on this variable wrt source node
	      std::string var_production = boost::str(boost::format(" source_%d_demand_%d LIM%d 1") % i % j % i);
	      out << var_production << "\n";
	  
	      if(is_source_geq_demand)
		{
		  // constraint on this variable wrt demand node
		  std::string var_demand = boost::str(boost::format(" source_%d_demand_%d EQN%d 1") % i % j % j);
		  out << var_demand << "\n";
		}
	      else
		{
		  std::string var_demand = boost::str(boost::format(" source_%d_demand_%d LIMB%d 1") % i % j % j);
		  out << var_demand << "\n";
		  std::string var_general_lower_bound = boost::str(boost::format(" source_%d_demand_%d LIMC1 1") % i % j);
		  out << var_general_lower_bound << "\n";
		  // std::string var_general_upper_bound = boost::str(boost::format(" source_%d_demand_%d LIMD1 1") % i % j);
		  // out << var_general_upper_bound << "\n";
		}
	    }
	}
  
      // MPS section: right hand side b (Ax \leq b) and c0 (=0 here)
      //ii-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=

      out << "RHS" << "\n";
  
      // source nodes: update mass in the constraints
      sib =  Vertices_accessor::vertices_begin(source),
	sie = Vertices_accessor::vertices_end(source);
      for( ; sib != sie; sib++)
	{
	  v_s = *sib;
	  int i = Vertices_accessor::get_index(source, v_s);
	  double sou = v2mass[v_s];
	  std::string bound_production_constraints = boost::str(boost::format(" RHS1 LIM%d %.20f") % i % sou);
	  out << bound_production_constraints << "\n";
	}

      // demand nodes: : update mass in the constraints
      dib =  Vertices_accessor::vertices_begin(demand),
	die = Vertices_accessor::vertices_end(demand);
      for(; dib != die; dib++)
	{
	  v_d = *dib;
	  int j = Vertices_accessor::get_index(demand, v_d);
	  double dem = Vertices_accessor::get_mass(demand, v_d);
	  if(is_source_geq_demand)
	    {
	      std::string bound_demand_constraints = boost::str(boost::format(" RHS1 EQN%d %.20f") % j % dem);
	      out << bound_demand_constraints << "\n";
	    }
	  else
	    {
	      std::string bound_demand_constraints = boost::str(boost::format(" RHS1 LIMB%d %.20f") % j % dem);
	      out << bound_demand_constraints << "\n";
	      std::string lower_bound = boost::str(boost::format(" RHS1 LIMC1 %.20f") % lower_bound_parameter);
	      out << lower_bound << "\n";
	      // std::string upper_bound = boost::str(boost::format(" RHS1 LIMD1 %.20f") % upper_bound_parameter);
	      // out << upper_bound << "\n";
	    }
	}
  
      // MPS section: upper and lower bounds
      //ii-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=
      out << "BOUNDS" << "\n";
  
      // bipartite graph: the flow must be positive
      sib =  Vertices_accessor::vertices_begin(source),
	sie = Vertices_accessor::vertices_end(source);
      for(; sib != sie; sib++)
	{ 
	  v_s = *sib;
	  int i = Vertices_accessor::get_index(source, v_s);
      
	  dib =  Vertices_accessor::vertices_begin(demand),
	    die = Vertices_accessor::vertices_end(demand);
	  for(; dib != die; dib++)
	    {
	      v_d = *dib;
	      int j = Vertices_accessor::get_index(demand, v_d);
	      std::string var_lower_bounds = boost::str(boost::format(" LO BND1 source_%d_demand_%d 0") % i % j);
	      out << var_lower_bounds << "\n";
	    }
	}
  
      out << "ENDATA" << "\n";
      out.close();
    }





    //i===============================================================================
    template<class VerticesAccessor, class DistanceFunctor>
    void T_Earth_mover_distance<VerticesAccessor,DistanceFunctor>::
    solve_LP(Vertices_container& source, Vertices_container& demand, const std::string& mps_fname, std::ostream& out_stats, unsigned verbose)const
    {  
      std::ifstream in(mps_fname.c_str());
      Program qp(in); // read program from file

      if (! qp.is_valid())
	{
	  std::cerr << qp.get_error() << "\n";
	}
      assert (qp.is_valid()); // we should have a valid mps file
  
      // solve the program, using ET as the exact type
      Solution s = CGAL::solve_quadratic_program(qp, ET());
      // output solution
      if(verbose % 2 == 1)
	out_stats << s;

      //http://doc.cgal.org/latest/QP_solver/classCGAL_1_1Quadratic__program__solution.html
      typename Solution::Variable_value_iterator 
	itb = s.variable_values_begin(), ite = ite = s.variable_values_end();
      if(verbose % 2 == 1)
	for(; itb != ite; itb++)
	  out_stats << *itb;
    
      // tplan.record_for_edge(,,,);
    }

    // todo: specific name for lp_solve output
    // todo: parse line:
    // Value of objective function: 1891.00000000
    // todo: add cost in tplan
    // todo: harness verbose level for lp_solve
    template<class VerticesAccessor, class DistanceFunctor>
    void T_Earth_mover_distance<VerticesAccessor,DistanceFunctor>::
    process_with_lp_solve(Vertices_container& source, Vertices_container& demand, Transportation_plan& tplan, const std::string& ifname, std::ostream& out_stats, unsigned verbose)const
    {
      boost::regex mps_suffix_re("\\.mps");
      std::string repl = ".res";
      std::string ofname = boost::regex_replace(ifname, mps_suffix_re, repl);
      //std::cout << ofname;
  
      boost::format fm("lp_solve -fmps %s > %s"); fm % ifname % ofname;
      if(verbose % 2 == 1)
	out_stats << "STEP: solving the LP with lp_solve..." << std::endl;
      int code = system(fm.str().c_str());
      if(verbose % 2 == 1)
	out_stats << "Done with exit code " << code << "\n\n";
  
      // regex to parse a line found in a solution generated by lp_solve:
      // std::string str = "source_12_demand_23               34";
      //boost::regex e("source_(\\d+)_demand_(\\d+)\\s+(\\d+)", boost::regbase::normal | boost::regbase::icase);
      boost::regex e("source_(\\d+)_demand_(\\d+)\\s+(.*)", boost::regbase::normal | boost::regbase::icase);
  
      // result produced by lp_solve
      std::ifstream myfile (ofname.c_str());
      std::string line;
      if (myfile.is_open())
	{
	  if(verbose % 2 == 1)
	    out_stats << "STEP: parsing the result from lp_solve i.e. " << ofname << "\n\n";
	  unsigned nb_edges = 0;
	  float cumulative_flow = 0;
	  float cumulative_cost = 0;
	  while ( std::getline (myfile,line) )
	    {
	      //std::cout << line << '\n';
	      // ATT: matches.len() != matches.size() !!!!
	      boost::match_results< std::string::const_iterator > matches;
	      if (boost::regex_match(line, matches, e)){

		//for(std::size_t i = 0; i < matches.size(); i++) 
		//  std::cout << i << " " << matches[i] << "\n";
	    
		assert( matches.size() == 4 );
		int index_source = boost::lexical_cast<int>(matches[1]);
		int index_demand = boost::lexical_cast<int>(matches[2]);
		std::istringstream iss(matches[3]);
		float flow;
		iss >> flow;
		if (flow>0.)
		  {

		    //std::cout << boost::format("Flow along edge %d %d: %.2f\n") % index_source % index_demand % \cumulative_flow;
		    float distance = this->m_dist(Vertices_accessor::get_value(source, Vertices_accessor::get_rep(source, index_source)),
						  Vertices_accessor::get_value(demand, Vertices_accessor::get_rep(source, index_demand)));
		
		    nb_edges++;
		    tplan.record_for_edge(index_source, index_demand, flow, distance);
		    //std::cerr << distance << "\n";
	  
		    //record triples for serialization 
		    cumulative_flow += flow;
		    cumulative_cost += distance*flow;
		    tplan.record_triple(cumulative_cost, cumulative_flow, nb_edges);
		  }
	      }
	    }
	  //tplan.dump();
	  myfile.close();
	  //tplan.dump();

	}
    }
  
  }//end namespace CADS

}//end namespace SBL


#endif
