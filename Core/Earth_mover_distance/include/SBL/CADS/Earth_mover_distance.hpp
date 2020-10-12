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

// Using the MPS file format for LP
#include <SBL/CADS/Earth_mover_distance_LP_MPS_format_writer.hpp>
#include <SBL/CADS/Earth_mover_distance_LP_LP_format_writer.hpp>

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

    enum EMD_LP_solver_enum {EMD_LP_solver_LP_SOLVE, EMD_LP_solver_COIN_OR_CLP};
    enum EMD_LP_format_enum {EMD_LP_format_MPS, EMD_LP_format_LP};

    template<class VerticesAccessor, class DistanceFunctor = T_EMD_distance_default<VerticesAccessor> >
    class T_Earth_mover_distance
    {
    public:
      typedef T_Earth_mover_distance<VerticesAccessor, DistanceFunctor>                          Self;

      // Description of vertices
      typedef VerticesAccessor                                     Vertices_accessor;
      typedef typename VerticesAccessor::Vertices_container        Vertices_container;
      typedef  DistanceFunctor                                     Distance_functor;
      typedef typename VerticesAccessor::Vertex_rep                Vertex_rep;
      typedef typename Distance_functor::FT                                FT_flow_cost;

      typedef typename VerticesAccessor::FT                        FT_mass;
      typedef typename VerticesAccessor::Index_type                Index_type;
      typedef typename VerticesAccessor::Vertex_value              Vertex_value;
      typedef typename VerticesAccessor::Vertices_iterator         Vertices_iterator;

      typedef std::map<Vertex_rep, FT_mass>                        Vertex_to_corrected_mass_map;

      // Transportation plan
      typedef T_Earth_mover_distance_transportation_plan<Vertex_rep, FT_flow_cost>                                   Transportation_plan;

      typedef typename Transportation_plan::EMD_CC_stat_triple     EMD_CC_stat_triple;

    private:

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

      // Using the MPS and LP formats
      typedef T_EMD_LP_MPS_format_writer<Vertices_accessor, Distance_functor> EMD_LP_MPS_format_writer;
      typedef T_EMD_LP_LP_format_writer<Vertices_accessor, Distance_functor> EMD_LP_LP_format_writer;

    private:
      //Parameters
      static bool           s_verbose;
      static std::ostream*  s_log;
    public:
      static std::string s_lp_solver_string;
      static EMD_LP_solver_enum s_lp_solver;
      static EMD_LP_format_enum s_lp_format;
    private:
      //Internal
      Distance_functor              m_dist;

      //Constructor

    public:

      inline T_Earth_mover_distance(const Distance_functor& dist = Distance_functor());

      //Parameters

    public:
      static void set_verbose_mode(unsigned verbose){
	if(verbose > 3) Self::s_verbose = 3; else Self::s_verbose = verbose;}

      static void set_log(std::ostream& out) {Self::s_log = &out;}
      static void set_solver(EMD_LP_solver_enum solver) {Self::s_lp_solver = solver; }

    public:
      // Functor
      inline Transportation_plan operator()(Vertices_container& source, Vertices_container& demand, const std::string& filename_prefix = "linear_program_solver")const;

    private:

      void solve_LP_cgal(Vertices_container& source, Vertices_container& demand, const std::string& mps_fname, std::ostream& out_stats, unsigned verbose)const;

      void process_with_lp_solve(Vertices_container& source, Vertices_container& demand, Transportation_plan& tplan, const std::string& ifname, std::ostream& out_stats, unsigned verbose)const;

      void process_with_coin_or_clp(Vertices_container& source, Vertices_container& demand, Transportation_plan& tplan, const std::string& ifname, std::ostream& out_stats, unsigned verbose)const;



    };//end class T_Earth_mover_distance



 //i===============================================================================
 //Implementation
 //i===============================================================================

template<class VerticesAccessor, class DistanceFunctor>
bool T_Earth_mover_distance<VerticesAccessor, DistanceFunctor>::s_verbose = false;

template<class VerticesAccessor, class DistanceFunctor>
std::ostream* T_Earth_mover_distance<VerticesAccessor, DistanceFunctor>::s_log = &std::cout;

template<class VerticesAccessor, class DistanceFunctor>
std::string T_Earth_mover_distance<VerticesAccessor, DistanceFunctor>::s_lp_solver_string = "lp_solve";

template<class VerticesAccessor, class DistanceFunctor>
EMD_LP_solver_enum T_Earth_mover_distance<VerticesAccessor, DistanceFunctor>::s_lp_solver = EMD_LP_solver_LP_SOLVE;

template<class VerticesAccessor, class DistanceFunctor>
EMD_LP_format_enum T_Earth_mover_distance<VerticesAccessor, DistanceFunctor>::s_lp_format = EMD_LP_format_MPS;


    template<class VerticesAccessor, class DistanceFunctor>
    T_Earth_mover_distance<VerticesAccessor, DistanceFunctor>::
    T_Earth_mover_distance(const Distance_functor& dist)
      : m_dist(dist)
    {}

    template<class VerticesAccessor, class DistanceFunctor>
    typename T_Earth_mover_distance<VerticesAccessor, DistanceFunctor>::Transportation_plan
    T_Earth_mover_distance<VerticesAccessor, DistanceFunctor>::
    operator()(Vertices_container& source, Vertices_container& demand, const std::string& filename_prefix)const
    {
      if (Self::s_lp_solver_string == "clp")
	Self::s_lp_solver = EMD_LP_solver_COIN_OR_CLP;

      Transportation_plan tplan;
      // this->dump_LP_into_MPS_file(source, demand, tplan, filename_prefix + "_input.mps", *Self::s_log, Self::s_verbose);
      std::string ofname_mps = filename_prefix + "_input.mps";
      std::string ofname_lp = filename_prefix + "_input.lp";

      //  cumulative_mass_source_demand_mps
      std::pair<double,double> Ws_Wd_mps =
	EMD_LP_MPS_format_writer::dump_LP_into_MPS_file(source, demand, this->m_dist, ofname_mps, *Self::s_log, Self::s_verbose);
      //  cumulative_mass_source_demand_lp
      std::pair<double,double>  Ws_Wd_lp =
	EMD_LP_LP_format_writer::dump_LP_into_LP_file(source, demand, this->m_dist, ofname_lp, *Self::s_log, Self::s_verbose);

      //std::cerr << "debug--check source " << get<0>(Ws_Wd_mps) << " " << get<0>(Ws_Wd_lp) << "\n";
      //std::cerr << "debug--check demand " << get<1>(Ws_Wd_mps) << " " << get<1>(Ws_Wd_lp) << "\n";
      tplan.set_total_source_flow(std::get<0>(Ws_Wd_mps));
      tplan.set_total_demand_flow(std::get<1>(Ws_Wd_mps));

      if (Self::s_lp_solver == EMD_LP_solver_LP_SOLVE){
		*Self::s_log << "==== Solving LP with lp-solve\n";
		this->process_with_lp_solve(source, demand, tplan, filename_prefix + "_input.mps", *Self::s_log, Self::s_verbose);
		return tplan;
	  }
      else if (Self::s_lp_solver == EMD_LP_solver_COIN_OR_CLP){
		*Self::s_log << "===== Solving LP with COIN OR clp\n";
		this->process_with_coin_or_clp(source, demand, tplan, filename_prefix + "_input.lp", *Self::s_log, Self::s_verbose);
		return tplan;
	  }
      else {assert(0); return tplan;}
    }





    //i===============================================================================
    template<class VerticesAccessor, class DistanceFunctor>
    void T_Earth_mover_distance<VerticesAccessor,DistanceFunctor>::
    solve_LP_cgal(Vertices_container& source, Vertices_container& demand, const std::string& mps_fname, std::ostream& out_stats, unsigned verbose)const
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
/* Example .res generated by lp_solve
Value of objective function: 0.50688672
Actual values of the variables:
source_0_demand_0        0.336667
source_0_demand_1               0
source_1_demand_0        0.153333
source_1_demand_1        0.183333
source_2_demand_0               0
source_2_demand_1        0.316667
*/

    template<class VerticesAccessor, class DistanceFunctor>
    void T_Earth_mover_distance<VerticesAccessor,DistanceFunctor>::
    process_with_lp_solve(Vertices_container& source, Vertices_container& demand, Transportation_plan& tplan, const std::string& ifname, std::ostream& out_stats, unsigned verbose)const
    {
      double objective = -1;
      
      // infer the filename to be dumped by lp_solve, using a regex
      //ii-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=
      boost::regex mps_suffix_re("\\.mps");
      std::string repl = ".res";
      std::string ofname = boost::regex_replace(ifname, mps_suffix_re, repl);
      //std::cout << ofname;

      // execution: fork the lp_solve process
      //ii-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=
      boost::format fm("lp_solve -fmps %s > %s"); fm % ifname % ofname;
      if(verbose % 2 == 1) out_stats << "STEP: running " << fm.str() << std::endl;
      int code = system(fm.str().c_str());
      if(verbose % 2 == 1) out_stats << "Done with exit code " << code << "\n\n";

      // parse the output file, and store the result into tplan
      //ii-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=
      // Value of objective function: 0.50688672
      boost::regex obj_re("Value of objective function:\\s+(\\d*\\.?\\d+)");
      
      // regex to parse a line found in a solution generated by lp_solve:
      // source_0_demand_0        0.336667
      boost::regex e("source_(\\d+)_demand_(\\d+)\\s+(.*)", boost::regbase::normal | boost::regbase::icase);

      // result produced by lp_solve
      std::ifstream myfile (ofname.c_str());
      std::string line;
      if (myfile.is_open()){
	  if(verbose % 2 == 1)	    out_stats << "STEP: parsing the result from lp_solve i.e. " << ofname << "\n\n";
	  unsigned nb_edges = 0;
	  float cumulative_flow = 0;
	  float cumulative_cost = 0;

	  // ATT: matches.len() != matches.size() !!!!
	  while ( std::getline (myfile,line) ){
	      boost::match_results< std::string::const_iterator > match, matches;
	      
	      // objective of the functional
	      if (boost::regex_search(line, match, obj_re)){
		std::cerr << match.size();
		assert( match.size() == 2 );
		objective = boost::lexical_cast<double>(match[1]);
		tplan.record_objective(objective);
	      }
	      // flow along one edge
	      else if (boost::regex_match(line, matches, e)){
		assert( matches.size() == 4 );
		int index_source = boost::lexical_cast<int>(matches[1]);
		int index_demand = boost::lexical_cast<int>(matches[2]);
		std::istringstream iss(matches[3]);
		float flow;
		iss >> flow;
		if (flow>0.){
		    //std::cout << boost::format("Flow along edge %d %d: %.2f\n") % index_source % index_demand % \cumulative_flow;
		    float distance = this->m_dist(Vertices_accessor::get_value(source, Vertices_accessor::get_rep(source, index_source)),
						  Vertices_accessor::get_value(demand, Vertices_accessor::get_rep(demand, index_demand)));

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
	  myfile.close();
	  //tplan.dump(std::cout);
	}
    }

/* Example solution file on demos/data/test2d*
Optimal - objective value        0.513555
      0 source_0_demand_0            0.33                       0
      1 source_0_demand_1               0                       1
      2 source_1_demand_0               0                       0
      3 source_1_demand_1            0.33                       0
      4 source_2_demand_0            0.16                       0
      5 source_2_demand_1            0.17                       0
*/
    template<class VerticesAccessor, class DistanceFunctor>
    void T_Earth_mover_distance<VerticesAccessor,DistanceFunctor>::
    process_with_coin_or_clp(Vertices_container& source, Vertices_container& demand, Transportation_plan& tplan, const std::string& ifname, std::ostream& out_stats, unsigned verbose)const
    {
      double objective = -1;
      // infer the filename to be dumped by lp_solve, using a regex
      //ii-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=
      boost::regex lp_suffix_re("\\.lp");
      std::string repl = ".txt";
      std::string ofname = boost::regex_replace(ifname, lp_suffix_re, repl);
      //std::cout << ofname;

      // execution: fork the clp process
      // clp linear_program_solver_input.lp -primals -solu sol-primals.txt
      // clp linear_program_solver_input.lp -duals -solu sol-duals.txt
      //ii-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=
      boost::format fm("clp %s -primals -solu %s"); fm % ifname % ofname;
      if(verbose % 2 == 1) out_stats << "STEP: running " << fm.str() << std::endl;
      int code = system(fm.str().c_str());
      if(verbose % 2 == 1) out_stats << "Done with exit code " << code << "\n\n";

      // parse the output file, and store the result into tplan
      //ii-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=
      // regex to parse a line found in a solution generated by lp_solve:

      //Optimal - objective value        0.513555
      boost::regex obj_re("objective value\\s+(\\d*\\.?\\d+)");
      // Flow along one edge
      // 5 source_2_demand_1               0.17                       0
      boost::regex e("\\s*(\\d+)\\s+source_(\\d+)_demand_(\\d+)\\s+(\\d*\\.?\\d+)\\s+(\\d+)", boost::regbase::normal | boost::regbase::icase);
      
      // result produced by lp_solve
      std::ifstream myfile (ofname.c_str());
      std::string line;
      if (myfile.is_open()){
		if(verbose % 2 == 1)	    out_stats << "STEP: parsing the result from clp i.e. " << ofname << "\n\n";
	  unsigned nb_edges = 0;
	  float cumulative_flow = 0;
	  float cumulative_cost = 0;

	  // with match: match the entire character sequence
	  // ATT: matches.len() != matches.size() !!!!
	  while ( std::getline (myfile,line) ){
	      boost::match_results< std::string::const_iterator > match, matches;
	      
	      // objective of the functional
	      if (boost::regex_search(line, match, obj_re)){
		std::cerr << match.size();
		assert( match.size() == 2 );
		objective = boost::lexical_cast<double>(match[1]);
		tplan.record_objective(objective);
	      }
	      // flow along one edge
	      else if (boost::regex_match(line, matches, e)){
		assert( matches.size() == 6 );
		int index_source = boost::lexical_cast<int>(matches[2]);
		int index_demand = boost::lexical_cast<int>(matches[3]);
		float flow = boost::lexical_cast<double>(matches[4]);
		if (flow>0.){
		  // std::cerr << boost::format("Flow along edge %d %d: %.2f\n") % index_source % index_demand % flow;
		  float distance = this->m_dist(Vertices_accessor::get_value(source, Vertices_accessor::get_rep(source, index_source)),
						Vertices_accessor::get_value(demand, Vertices_accessor::get_rep(demand, index_demand)));

		  nb_edges++;
		  tplan.record_for_edge(index_source, index_demand, flow, distance);
		  //std::cerr << distance << "\n";

		  //record triples for serialization
		  cumulative_flow += flow;
		  cumulative_cost += distance*flow;
		  tplan.record_triple(cumulative_cost, cumulative_flow, nb_edges);
		}//flow>0.
	      }//regex match
	  }// while getline
	  myfile.close();

	  // tplan.dump(std::cout);
      }// parse output file
    }// process with clp


  }//end namespace CADS

}//end namespace SBL


#endif
