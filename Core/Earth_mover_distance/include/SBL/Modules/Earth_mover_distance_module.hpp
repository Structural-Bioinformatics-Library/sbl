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
//                 Tom Dreyfus <tom.dreyfus@inria.fr>
//                 Dorian Mazauric <dorian.mazauric@inria.fr>
//                
//
#ifndef _SBL_MODULES_EARTH_MOVER_DISTANCE_MODULE_HPP_
#define _SBL_MODULES_EARTH_MOVER_DISTANCE_MODULE_HPP_

/**
   \file Earth_mover_distance_module.hpp

   \brief Application's module instantiating the earth mover distance algorithm.

   \author Frederic Cazals and Tom Dreyfus and Dorian Mazauric
*/

#ifndef _STL_FSTREAM_
#define _STL_FSTREAM_
#include <fstream>
#endif


#ifndef _SBL_CADS_EARTH_MOVER_DISTANCE_HPP_
#include <SBL/CADS/Earth_mover_distance.hpp>
#endif

#ifndef _SBL_CADS_EARTH_MOVER_DISTANCE_WITH_CONNECTIVITY_CONSTRAINTS_HPP_
#include <SBL/CADS/Earth_mover_distance_with_connectivity_constraints.hpp>
#endif

#ifndef _SBL_CADS_EARTH_MOVER_DISTANCE_TRANSPORTATION_PLAN_HPP_
#include <SBL/CADS/Earth_mover_distance_transportation_plan.hpp>
#endif

#ifndef _SBL_CADS_EARTH_MOVER_DISTANCE_CONNECTIVITY_CONSTRAINTS_CHECKER_HPP_
#include <SBL/CADS/Earth_mover_distance_connectivity_constraints_checker.hpp>
#endif

#ifndef _SBL_MODULES_MODULE_BASE_HPP_
#include <SBL/Modules/Module_base.hpp>
#endif

#ifndef _BOOST_SERIALIZATION_LIST_HPP_
#define _BOOST_SERIALIZATION_LIST_HPP_
#include <boost/serialization/list.hpp>
#endif

#ifndef _BOOST_GRAPH_GRAPHVIZ_HPP_
#define _BOOST_GRAPH_GRAPHVIZ_HPP_
#include <boost/graph/graphviz.hpp>
#endif

#ifndef _BOOST_REGEX_HPP_
#define _BOOST_REGEX_HPP_
#include <boost/regex.hpp>
#endif

namespace std
{
  inline std::istream& operator>>(std::istream& in, Algorithm_type& algo)
  {
    std::string s;
    in >> s;
    if(s.compare("reg") == 0)
      algo = AT_regular;
    else if(s.compare("star") == 0)
      algo = AT_star;
    return in;
  }
  inline std::ostream& operator<<(std::ostream& out, const Algorithm_type& algo)
  {
    switch(algo)
      {
      case AT_regular : out << "reg"; break;
      case AT_star : out << "star"; break;
      }
    return out;
  }
  inline std::istream& operator>>(std::istream& in, Edge_selection_strategy& edge_sel)
  {
    std::string s;
    in >> s;
    if(s.compare("min-cost") == 0)
      edge_sel = ESS_min_cost;
    else if(s.compare("first-found") == 0)
      edge_sel = ESS_first_found;
    return in;
  }
  inline std::ostream& operator<<(std::ostream& out, const Edge_selection_strategy& edge_sel)
  {
    switch(edge_sel)
      {
      case ESS_min_cost : out << "min-cost"; break;
      case ESS_first_found : out << "first-found"; break;
      }
    return out;
  }
  inline std::istream& operator>>(std::istream& in, Recursion_mode& rec_mode)
  {
    std::string s;
    in >> s;
    if(s.compare("coarse") == 0)
      rec_mode = RM_coarse;
    else if(s.compare("refined") == 0)
      rec_mode = RM_refined;
    return in;
  }
  inline std::ostream& operator<<(std::ostream& out, const Recursion_mode& rec_mode)
  {
    switch(rec_mode)
      {
      case RM_coarse : out << "coarse"; break;
      case RM_refined : out << "refined"; break;
      }
    return out;
  }
}

namespace SBL
{

  namespace Modules
  {

    //List of classes
    template <class ModuleTraits> class T_Earth_mover_distance_module;

    /**
       \sbl_add_package_main_class{Earth_mover_distance, T_Earth_mover_distance_module,
       AApplication's module instantiating the eartyh mover distance algorithm.,

       \tparam ModuleTraits Traits class for the module (see \sbl_ref_user_manual{Earth_mover_distance} user's manual).

       \tparam ModuleInput ...
       }
    */
    template <class ModuleTraits>
    class T_Earth_mover_distance_module : public SBL::Modules::Module_base
    {

      //Types

    public:

      typedef T_Earth_mover_distance_module<ModuleTraits>            Self;

      typedef SBL::Modules::Module_base                                           Base;

      //! \name Traits Requirements
      //! @{

    public:

      typedef typename ModuleTraits::EMD_graph                                                      EMD_graph;

      typedef typename ModuleTraits::EMD_distance_base                                              EMD_distance_base;

      typedef typename ModuleTraits::EMD_vertex_info_accessor                                       EMD_vertex_info_accessor;
    
      //! @}
      //! \name Internal Types
      //! @{

    private:

      struct Distance_on_Point_dD_for_graph;
      
      typedef boost::graph_traits<EMD_graph>                                                        EMD_graph_traits;

      //! @}
      //! \name Output Types
      //! @{

    public:

      typedef T_Earth_mover_distance<EMD_vertex_info_accessor, Distance_on_Point_dD_for_graph>      EMD_WCC_engine;

      typedef T_Earth_mover_distance_with_connectivity_constraints<EMD_graph, EMD_distance_base,
								   EMD_vertex_info_accessor>        EMD_CC_engine;

      typedef typename EMD_WCC_engine::Transportation_plan  Transportation_plan;

      typedef typename EMD_CC_engine::Transportation_plan  Transportation_plan_with_cc;
      
      struct EMD_engine
      {
	EMD_CC_engine*  emd_cc;
	EMD_CC_engine*  emd_cc_sym;
	EMD_WCC_engine* emd_wcc;
	EMD_WCC_engine* emd_wcc_sym;
	inline EMD_engine(void)
	  : emd_cc(NULL),
	    emd_cc_sym(NULL),
	    emd_wcc(NULL),
	    emd_wcc_sym(NULL)
	{
	}
      };

      typedef T_Earth_mover_distance_connectivity_constraints_checker<EMD_graph,
								      Transportation_plan>     Earth_mover_distance_checker;

      //! \name Attributes
      //! @{

    private:

      //! Output diagram
      EMD_engine                                   m_emd_engine;

      EMD_graph*                                   m_source_graph;

      EMD_graph*                                   m_target_graph;

      EMD_vertex_info_accessor*                    m_info_source;

      EMD_vertex_info_accessor*                    m_info_target;

      static bool                                         s_with_cc_constraints;

      static Algorithm_type                               s_algo_type;

      static Edge_selection_strategy                      s_edge_selection;
      
      static Recursion_mode                               s_recursion_mode;
      
      static bool                                         s_symmetric_mode;
      
      static typename EMD_distance_base::FT               s_flow_threshold_dot;

      //! @}
      //! \name Constructors
      //! @{
    
    public:
  
      //! Constructs the module.
      inline T_Earth_mover_distance_module(void);
  
      //! Constructs the module.
      inline T_Earth_mover_distance_module(const Self& other);

      //! \cond INTERNAL_PUBLIC_METHODS
      //! \brief Destructs the alpha-complex.
      inline ~T_Earth_mover_distance_module(void);
      //! \endcond

      //! @}
      //! \name Input Accessors
      //! @{
    
    public:

      inline EMD_graph*& get_source_graph(void);

      inline EMD_graph*& get_target_graph(void);

      //! @}
      //! \name Output Accessors
      //! @{
    
    public:

      //! Const access to the diagram.
      inline const EMD_engine& get_emd_engine(void)const;

      //! Access to the diagram.
      inline EMD_engine& get_emd_engine(void);

      //! @}
      //! \name Mandatory Requirements
      //! @{
    
    public:

      inline boost::program_options::options_description add_options(void)const;

      //! \copydoc SBL::Modules::Module_base::run
      inline void run(unsigned verbose, std::ostream& out);

      //! \copydoc SBL::Modules::Module_base::is_runnable
      inline bool is_runnable(void)const;

      //! \copydoc SBL::Modules::Module_base::statistics
      inline void statistics(std::ostream& out);

      //! \copydoc SBL::Modules::Module_base::clone
      inline Self* clone(void)const;

      //! \copydoc SBL::Modules::Module_base::get_name
      inline std::string get_name(void)const;

      //! @}
      //! \name Optional Requirements
      //! @{    
    
    public:

      inline std::string get_output_prefix(void)const;

      //Reimplement the report method of the base class
      inline void report(const std::string& prefix);

      //! @}
      //! \name Internal Methods
      //! @{   

    private:

      template <class TransportationPlan>
      inline void print_transportation_plan_graph(const std::string& prefix, TransportationPlan& tplan, bool is_symmetric);

      //! @}

    };//end class T_Earth_mover_distance_module
  
    //Implementation


    template <class ModuleTraits>
    struct T_Earth_mover_distance_module<ModuleTraits>::Distance_on_Point_dD_for_graph
    {
  
      typedef double                                                   FT;

      typedef FT                                                       Distance_number_type;

      typedef typename EMD_graph_traits::vertex_descriptor             Point;
  
      EMD_graph& m_g_one;

      EMD_graph& m_g_two;
  
      inline Distance_on_Point_dD_for_graph(EMD_graph& g_one, EMD_graph& g_two) 
	: m_g_one(g_one), 
	  m_g_two(g_two)
      {
      }
  
      inline FT operator()(Point v_one, Point v_two)
      {
	return EMD_distance_base()(this->m_g_one[v_one], this->m_g_two[v_two]);
      }
    };

    template <class ModuleTraits>
    bool T_Earth_mover_distance_module<ModuleTraits>::s_with_cc_constraints = false;

    template <class ModuleTraits>
    Algorithm_type
    T_Earth_mover_distance_module<ModuleTraits>::s_algo_type = AT_regular;

    template <class ModuleTraits>
    Edge_selection_strategy
    T_Earth_mover_distance_module<ModuleTraits>::s_edge_selection = ESS_min_cost;

    template <class ModuleTraits>
    Recursion_mode
    T_Earth_mover_distance_module<ModuleTraits>::s_recursion_mode = RM_refined;

    template <class ModuleTraits>
    bool
    T_Earth_mover_distance_module<ModuleTraits>::s_symmetric_mode = false;

    template <class ModuleTraits>
    typename T_Earth_mover_distance_module<ModuleTraits>::EMD_distance_base::FT
    T_Earth_mover_distance_module<ModuleTraits>::s_flow_threshold_dot = 0;

    //! \cond INTERNAL_PUBLIC_METHODS
    template <class ModuleTraits>
    T_Earth_mover_distance_module<ModuleTraits>::
    T_Earth_mover_distance_module(void)
      : Base(),
	m_emd_engine(),
	m_source_graph(NULL),
	m_target_graph(NULL),
	m_info_source(NULL),
	m_info_target(NULL)
    {
    }

    template <class ModuleTraits>
    T_Earth_mover_distance_module<ModuleTraits>::
    T_Earth_mover_distance_module(const Self& other)
      : Base(),
	m_emd_engine(),
	m_source_graph(NULL),
	m_target_graph(NULL),
	m_info_source(NULL),
	m_info_target(NULL)
    {
    }
  
    template <class ModuleTraits>
    T_Earth_mover_distance_module<ModuleTraits>::
    ~T_Earth_mover_distance_module(void)
    {
      
      if(this->m_emd_engine.emd_wcc != NULL)
	delete this->m_emd_engine.emd_wcc;
      this->m_emd_engine.emd_wcc = NULL;
      
      if(this->m_emd_engine.emd_cc != NULL)
	delete this->m_emd_engine.emd_cc;
      this->m_emd_engine.emd_cc = NULL;
      
      if(this->m_emd_engine.emd_wcc_sym != NULL)
	delete this->m_emd_engine.emd_wcc_sym;
      this->m_emd_engine.emd_wcc_sym = NULL;
      
      if(this->m_emd_engine.emd_cc_sym != NULL)
	delete this->m_emd_engine.emd_cc_sym;
      this->m_emd_engine.emd_cc_sym = NULL;
      
      if(this->m_info_source != NULL)
	delete this->m_info_source;
      this->m_info_source = NULL;
      
      if(this->m_info_target != NULL)
	delete this->m_info_target;
      this->m_info_target = NULL;
    }

    //! \endcond    

    template <class ModuleTraits>
    boost::program_options::options_description
    T_Earth_mover_distance_module<ModuleTraits>::
    add_options(void)const
    {
      boost::program_options::options_description options("Earth Mover Distance (EMD)");
      options.add_options()
	("with-connectivity-constraints", boost::program_options::value<bool>(&Self::s_with_cc_constraints)->default_value(false)->implicit_value(true),"Run EMD-CC instead of EMD.")
	("algorithm", boost::program_options::value<Algorithm_type>(&Self::s_algo_type)->default_value(AT_regular), "Algorithm when constrained: reg for regular or star for star.")
	("edge-selection", boost::program_options::value<Edge_selection_strategy>(&Self::s_edge_selection)->default_value(ESS_min_cost), "With connectivity constraints, edge selection: min-cost or first-found -- default is min-cost.")
	("recursion-mode", boost::program_options::value<Recursion_mode>(&Self::s_recursion_mode)->default_value(RM_refined), "With connectivity constraints, recursion mode: refined or coarse -- default is refined")
	("symmetric-mode", boost::program_options::value<bool>(&Self::s_symmetric_mode)->default_value(false)->implicit_value(true), "With connectivity constraints,  compute EMD-CC both ways (N.B: EMD is symmetric).")
	("dot-flow-threshold", boost::program_options::value<typename EMD_distance_base::FT>(&Self::s_flow_threshold_dot)->default_value(0, "0"), "Removes edges with smaller flow than the threhold from the dot file.");
      return options;
    }
    
    template <class ModuleTraits>
    typename T_Earth_mover_distance_module<ModuleTraits>::EMD_graph*&
    T_Earth_mover_distance_module<ModuleTraits>::
    get_source_graph(void)
    {
      return this->m_source_graph;
    }
    
    template <class ModuleTraits>
    typename T_Earth_mover_distance_module<ModuleTraits>::EMD_graph*&
    T_Earth_mover_distance_module<ModuleTraits>::
    get_target_graph(void)
    {
      return this->m_target_graph;
    }
    
    template <class ModuleTraits>
    const typename T_Earth_mover_distance_module<ModuleTraits>::EMD_engine&
    T_Earth_mover_distance_module<ModuleTraits>::
    get_emd_engine(void)const
    {
      return this->m_emd_engine;
    }

    template <class ModuleTraits>
    typename T_Earth_mover_distance_module<ModuleTraits>::EMD_engine&
    T_Earth_mover_distance_module<ModuleTraits>::
    get_emd_engine(void)
    {
      return this->m_emd_engine;
    }

    template <class ModuleTraits>
    void
    T_Earth_mover_distance_module<ModuleTraits>::
    run(unsigned verbose, std::ostream& out)
    {
      if(this->m_emd_engine.emd_cc != NULL)
	delete this->m_emd_engine.emd_cc;
      if(this->m_emd_engine.emd_wcc != NULL)
	delete this->m_emd_engine.emd_wcc;
      if(this->m_emd_engine.emd_cc_sym != NULL)
	delete this->m_emd_engine.emd_cc_sym;
      if(this->m_emd_engine.emd_wcc_sym != NULL)
	delete this->m_emd_engine.emd_wcc_sym;
      if(this->m_info_source != NULL)
	delete this->m_info_source;
      if(this->m_info_target != NULL)
	delete this->m_info_target;

      this->m_info_source = new EMD_vertex_info_accessor();
      this->m_info_source->init(this->m_source_graph);
      this->m_info_target = new EMD_vertex_info_accessor();
      this->m_info_target->init(this->m_target_graph);

      if(Self::s_with_cc_constraints)
	{

	  //put the two input graph
	  this->m_emd_engine.emd_cc = new EMD_CC_engine(*this->m_source_graph, *this->m_target_graph);
	  this->m_emd_engine.emd_cc->run_greedy_main(Self::s_algo_type, Self::s_edge_selection, Self::s_recursion_mode, out, verbose);

	  if(Self::s_symmetric_mode)
	    {
	      this->m_emd_engine.emd_cc_sym = new EMD_CC_engine(*this->m_target_graph, *this->m_source_graph);
	      this->m_emd_engine.emd_cc_sym->run_greedy_main(Self::s_algo_type, Self::s_edge_selection, Self::s_recursion_mode, out, verbose);
	    }
	}
      else
	{
	  Distance_on_Point_dD_for_graph dist(*this->m_source_graph, *this->m_target_graph);
	  this->m_emd_engine.emd_wcc = new EMD_WCC_engine(*this->m_info_source, *this->m_info_target, dist);
	
	  this->m_emd_engine.emd_wcc->dump_LP_into_MPS_file("linear_program_solver_input.mps", out, verbose);
	  this->m_emd_engine.emd_wcc->process_with_lp_solve("linear_program_solver_input.mps", out, verbose);
	  
	  Transportation_plan& tplan = this->m_emd_engine.emd_wcc->get_transportation_plan();
	  Earth_mover_distance_checker checker(*this->m_source_graph, *this->m_target_graph, tplan, out, verbose);

	  if(Self::s_symmetric_mode)
	    {
	      Distance_on_Point_dD_for_graph dist_sym(*this->m_target_graph, *this->m_source_graph);
	      if(verbose)
		out << std::endl;
	      this->m_emd_engine.emd_wcc_sym = new EMD_WCC_engine(*this->m_info_target, *this->m_info_source, dist_sym);
	
	      this->m_emd_engine.emd_wcc_sym->dump_LP_into_MPS_file("linear_program_solver_input_sym.mps", out, verbose);
	      this->m_emd_engine.emd_wcc_sym->process_with_lp_solve("linear_program_solver_input_sym.mps", out, verbose);
	  
	      Transportation_plan& tplan_sym = this->m_emd_engine.emd_wcc_sym->get_transportation_plan();
	      Earth_mover_distance_checker checker_sym(*this->m_target_graph, *this->m_source_graph, tplan_sym, out, verbose);
	    }
	}
    }

    template <class ModuleTraits>
    bool
    T_Earth_mover_distance_module<ModuleTraits>::
    is_runnable(void)const
    {
      return this->m_source_graph != NULL && this->m_target_graph != NULL;
    }

    template <class ModuleTraits>
    void
    T_Earth_mover_distance_module<ModuleTraits>::
    statistics(std::ostream& out)
    {
      if(this->m_emd_engine.emd_wcc != NULL)
	{
	  out << "EMD without connectivity constraint..." << std::endl;
	  this->m_emd_engine.emd_wcc->dump_transportation_plan(out);
	  if(Self::s_symmetric_mode)
	    {
	      out << "EMD without connectivity constraint, symmetric..." << std::endl;
	      this->m_emd_engine.emd_wcc_sym->dump_transportation_plan(out);
	    }
	}
      else if(this->m_emd_engine.emd_cc != NULL)
	{
	  out << "EMD with connectivity constraints..." << std::endl;
	  this->m_emd_engine.emd_cc->dump_transportation_plan(out);
	  if(Self::s_symmetric_mode)
	    {
	      out << "EMD with connectivity constraints, symmetric..." << std::endl;
	      this->m_emd_engine.emd_cc_sym->dump_transportation_plan(out);
	    }
	}
    }

    template <class ModuleTraits>
    T_Earth_mover_distance_module<ModuleTraits>*
    T_Earth_mover_distance_module<ModuleTraits>::
    clone(void)const
    {
      return new Self(*this);
    }

    template <class ModuleTraits>
    std::string
    T_Earth_mover_distance_module<ModuleTraits>::
    get_name(void)const
    {
      return "SBL::Modules::T_Earth_mover_distance_module";
    }

    template <class ModuleTraits>
    std::string
    T_Earth_mover_distance_module<ModuleTraits>::
    get_output_prefix(void)const
    {
      std::string prefix = "";

      if(Self::s_with_cc_constraints)
	{
	  prefix += "_with_cc_constraints_";

	  if(Self::s_algo_type == AT_star)
	    prefix += "_algo_star_";
	  else if(Self::s_algo_type == AT_regular)
	    prefix += "_algo_regular_";

	  if(Self::s_edge_selection == ESS_first_found)
	    prefix += "_edge_selection_first_found_";
	  else if(Self::s_edge_selection == ESS_min_cost)
	    prefix += "_edge_selection_min_cost_";

	  if(Self::s_recursion_mode == RM_refined)
	    prefix += "_recursion_refined_";
	  else if(Self::s_recursion_mode == RM_coarse)
	    prefix += "_recursion_coarse_";

	}

      if(Self::s_symmetric_mode)
	prefix += "_symmetric_mode_";
      return prefix;
    }

    template <class ModuleTraits>
    void
    T_Earth_mover_distance_module<ModuleTraits>::
    report(const std::string& prefix)
    {
      if(this->m_emd_engine.emd_wcc != NULL)
	{	
	  std::ofstream out((prefix + "_emd_engine.xml").c_str());
	  boost::archive::xml_oarchive* poa = new boost::archive::xml_oarchive(out);
	  *poa << boost::serialization::make_nvp("engine", *this->m_emd_engine.emd_wcc);
	  Transportation_plan& tplan = this->m_emd_engine.emd_wcc->get_transportation_plan();
	  Earth_mover_distance_checker checker(this->m_info_source->get_graph(), this->m_info_target->get_graph(), tplan, std::cout, false);
	  *poa << boost::serialization::make_nvp("connectivity_checker", checker);
	  delete poa;
	  out.close();
	  this->print_transportation_plan_graph(prefix, tplan, false);
	}
      else if(this->m_emd_engine.emd_cc != NULL)
	{
	  std::ofstream out((prefix + "_emd_engine.xml").c_str());
	  boost::archive::xml_oarchive* poa = new boost::archive::xml_oarchive(out);
	  *poa << boost::serialization::make_nvp("engine", *this->m_emd_engine.emd_cc);
	  delete poa;
	  out.close();
	  Transportation_plan_with_cc& tplan = this->m_emd_engine.emd_cc->get_transportation_plan();
	  this->print_transportation_plan_graph(prefix, tplan, false);
	}
	

      if(this->m_emd_engine.emd_wcc_sym != NULL)
	{	
	  std::ofstream out_sym((prefix + "_emd_engine_symmetric.xml").c_str());
	  boost::archive::xml_oarchive* poa_sym = new boost::archive::xml_oarchive(out_sym);
	  *poa_sym << boost::serialization::make_nvp("engine", *this->m_emd_engine.emd_wcc_sym);
	  Transportation_plan& tplan = this->m_emd_engine.emd_wcc_sym->get_transportation_plan();
	  Earth_mover_distance_checker checker(this->m_info_target->get_graph(), this->m_info_source->get_graph(), tplan, std::cout, false);
	  *poa_sym << boost::serialization::make_nvp("connectivity_checker", checker);
	  delete poa_sym;
	  out_sym.close();
	  this->print_transportation_plan_graph(prefix, tplan, true);
	}
      else if(this->m_emd_engine.emd_cc_sym != NULL)
	{
	  std::ofstream out_sym((prefix + "_emd_engine_symmetric.xml").c_str());
	  boost::archive::xml_oarchive* poa_sym = new boost::archive::xml_oarchive(out_sym);
	  *poa_sym << boost::serialization::make_nvp("engine", *this->m_emd_engine.emd_cc_sym);
	  delete poa_sym;
	  out_sym.close();
	  Transportation_plan_with_cc& tplan = this->m_emd_engine.emd_cc_sym->get_transportation_plan();
	  this->print_transportation_plan_graph(prefix, tplan, true);
	}
	

    }

    template <class ModuleTraits>
    template <class TransportationPlan>
    void
    T_Earth_mover_distance_module<ModuleTraits>::
    print_transportation_plan_graph(const std::string& prefix, TransportationPlan& tplan, bool is_symmetric)
    {

      std::string dot_file_name;
      if(is_symmetric)
	dot_file_name = prefix + "_transportation_plan_symmetric.dot";
      else
	dot_file_name = prefix + "_transportation_plan.dot";
      std::ofstream out(dot_file_name.c_str());

      out << "graph TransportationPlan {" << std::endl;
      out << "rankdir=TB" << std::endl;


      std::map<typename boost::graph_traits<EMD_graph>::vertex_descriptor, unsigned> to_indices_source;
      unsigned i = 0;
      out << "subgraph cluster_source {" << std::endl;
      out << "label=\"source\"" << std::endl;
      for(typename boost::graph_traits<EMD_graph>::vertex_iterator
	    it = boost::vertices(this->m_info_source->get_graph()).first; it != boost::vertices(this->m_info_source->get_graph()).second; it++, i++)
	{
	  out << "S" << i << ";" << std::endl;
	  to_indices_source.insert(std::make_pair(*it, i));
	}
      for(unsigned j = 0; j + 1 < i; j++)
	out << "S" << j << "--" << "S" << (j+1) << "[style=invis];" << std::endl;
      out << "}" << std::endl;


      std::map<typename boost::graph_traits<EMD_graph>::vertex_descriptor, unsigned> to_indices_target;
      i = 0;
      out << "subgraph cluster_target {" << std::endl;
      out << "label=\"target\"" << std::endl;
      for(typename boost::graph_traits<EMD_graph>::vertex_iterator
	    it = boost::vertices(this->m_info_target->get_graph()).first; it != boost::vertices(this->m_info_target->get_graph()).second; it++, i++)
	{
	  out << "T" << i << ";" << std::endl;
	  to_indices_target.insert(std::make_pair(*it, i));
	}
      for(unsigned j = 0; j + 1 < i; j++)
	out << "T" << j << "--" << "T" << (j+1) << "[style=invis];" << std::endl;
      out << "}" << std::endl;

      out << std::setprecision(2);
      for(typename TransportationPlan::Edge_vv_to_flow::const_iterator 
	    it = tplan.get_edge_to_flow_map().begin(); it != tplan.get_edge_to_flow_map().end(); it++)
	if(Self::s_flow_threshold_dot <= it->second)
	  {
	    if(is_symmetric)
	      out << "S" << to_indices_source[it->first.second] << " -- "
		  << "T" << to_indices_target[it->first.first] 
		  << "[constraint=false, style=dashed, label=\"("
		  << it->second << ", " <<  tplan.get_edge_to_cost_map()[it->first] << ")\"];" << std::endl;
	    else
	      out << "S" << to_indices_source[it->first.first] << " -- "
		  << "T" << to_indices_target[it->first.second] 
		  << "[constraint=false, style=dashed, label=\"("
		  << it->second << ", " <<  tplan.get_edge_to_cost_map()[it->first] << ")\"];" << std::endl;
	  }
      
      out << "}" << std::endl;

      out.close();
    }

  }//end namespace Modules

}//end namespace SBL

#endif
