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

#ifndef _BOOST_GRAPH_ADJ_LIST_SERIALIZE_HPP_
#define _BOOST_GRAPH_ADJ_LIST_SERIALIZE_HPP_
#include <boost/graph/adj_list_serialize.hpp>
#endif

namespace SBL
{

  namespace Modules
  {

    //List of classes
    template <class ModuleTraits> class T_Earth_mover_distance_module;

    /**
       \sbl_add_package_main_class{Earth_mover_distance, T_Earth_mover_distance_module,
       Application's module instantiating the eartyh mover distance algorithm.,

       \details

       Application's module instantiating the eartyh mover distance algorithm.

       \tparam ModuleTraits Traits class defining the types required by this module : the EMD_distance parameter is a distance functor between two input points\, and the EMD_vertices_accessor is a class defining accessors for the vertices of the input data structures (see SBL::CADS::T_Earth_mover_distance_vertices_accessor_vector or SBL::CADS::T_Earth_mover_distance_vertices_accessor_graph).
       }
    */
    template <class ModuleTraits>
    class T_Earth_mover_distance_module : public SBL::Modules::Module_base
    {

      //Types

    public:

      typedef T_Earth_mover_distance_module<ModuleTraits>            Self;

      typedef SBL::Modules::Module_base                              Base;

      //! \name Traits Requirements
      //! @{

    public:

      typedef typename ModuleTraits::EMD_distance                    EMD_distance;

      typedef typename ModuleTraits::EMD_vertices_accessor           EMD_vertices_accessor;

      typedef typename EMD_vertices_accessor::Vertices_container     Vertices_container;

      typedef typename EMD_vertices_accessor::Vertex_rep             Vertex_rep;

      typedef typename EMD_vertices_accessor::Index_type             Index_type;

      typedef typename EMD_vertices_accessor::Vertices_iterator      Vertices_iterator;
    
      //! @}
      //! \name Output Types
      //! @{

    public:

      typedef SBL::CADS::T_Earth_mover_distance<EMD_vertices_accessor, EMD_distance>                                 EMD_WCC_engine;
      typedef SBL::CADS::T_Earth_mover_distance_with_connectivity_constraints<EMD_vertices_accessor, EMD_distance>   EMD_CC_engine;

      typedef typename EMD_WCC_engine::Transportation_plan           Transportation_plan;
      typedef typename EMD_CC_engine::Transportation_plan            Transportation_plan_with_cc;
      
      struct Transportation_plans
      {
	Transportation_plan wcc;
	Transportation_plan wcc_sym;
	Transportation_plan_with_cc cc;
	Transportation_plan_with_cc cc_sym;
      };

      typedef SBL::CADS::T_Earth_mover_distance_connectivity_constraints_checker
      <EMD_WCC_engine>                                               Earth_mover_distance_checker;

      //! \name Attributes
      //! @{

    private:

      //Input
      Vertices_container*                          m_source;
      Vertices_container*                          m_demand;

      //Output
      Transportation_plans                         m_tplans;

      //Parameters

      static bool                                  s_with_cc_constraints;
      static bool                                  s_with_cc_checker;
      static bool                                  s_symmetric_mode;
      static typename EMD_distance::FT             s_flow_threshold_dot;
      static typename EMD_distance::FT             s_max_cost;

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

      inline Vertices_container*& get_source(void);

      inline Vertices_container*& get_demand(void);

      //! @}
      //! \name Output Accessors
      //! @{
    
    public:

      //! Const access to the transportation plans.
      inline const Transportation_plans& get_transportation_plans(void)const;

      //! Access to the transportation plans.
      inline Transportation_plans& get_transportation_plans(void);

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
      inline void dump_transportation_plan(TransportationPlan& tplan, std::ostream& out)const;
	
      template <class TransportationPlan>
      inline void print_transportation_plan_graph(const std::string& prefix, TransportationPlan& tplan, bool is_symmetric);

      //! @}

    };//end class T_Earth_mover_distance_module
  
    //Implementation

    template <class ModuleTraits>
    bool T_Earth_mover_distance_module<ModuleTraits>::s_with_cc_constraints = false;

    template <class ModuleTraits>
    bool T_Earth_mover_distance_module<ModuleTraits>::s_with_cc_checker = false;

    template <class ModuleTraits>
    bool
    T_Earth_mover_distance_module<ModuleTraits>::s_symmetric_mode = false;

    template <class ModuleTraits>
    typename T_Earth_mover_distance_module<ModuleTraits>::EMD_distance::FT
    T_Earth_mover_distance_module<ModuleTraits>::s_flow_threshold_dot = 0;

    template <class ModuleTraits>
    typename T_Earth_mover_distance_module<ModuleTraits>::EMD_distance::FT
    T_Earth_mover_distance_module<ModuleTraits>::s_max_cost = 0;

    //! \cond INTERNAL_PUBLIC_METHODS
    template <class ModuleTraits>
    T_Earth_mover_distance_module<ModuleTraits>::
    T_Earth_mover_distance_module(void)
      : Base(),
	m_source(NULL),
	m_demand(NULL)
    {
    }

    template <class ModuleTraits>
    T_Earth_mover_distance_module<ModuleTraits>::
    T_Earth_mover_distance_module(const Self& other)
      : Base(),
	m_source(NULL),
	m_demand(NULL)
    {
    }
  
    template <class ModuleTraits>
    T_Earth_mover_distance_module<ModuleTraits>::
    ~T_Earth_mover_distance_module(void)
    {
    }

    //! \endcond    

    template <class ModuleTraits>
    boost::program_options::options_description
    T_Earth_mover_distance_module<ModuleTraits>::
    add_options(void)const
    {
      boost::program_options::options_description options("Earth Mover Distance (EMD)");
      options.add_options()
	("lp-solver",  boost::program_options::value<std::string>(&EMD_WCC_engine::s_lp_solver_string)->default_value("lp_solve")->implicit_value("coin_or_clp"),"Solver: lp_solve or coin_or_clp.")
	("with-connectivity-constraints",  boost::program_options::value<bool>(&Self::s_with_cc_constraints)->default_value(false)->implicit_value(true),"Run EMD-CC instead of EMD.")
	("with-cc-checker", boost::program_options::bool_switch(&Self::s_with_cc_checker)->default_value(false),"Run the connectivity constraints checker in addition.")
	("algorithm", boost::program_options::value<SBL::CADS::EMD_algorithm_type>(&EMD_CC_engine::get_algorithm_type())->default_value(SBL::CADS::EMD_regular), "Algorithm when constrained:\n\t-- reg (default)\n\t-- star")
	("edge-selection", boost::program_options::value<SBL::CADS::EMD_edge_selection_strategy>(&EMD_CC_engine::get_edge_selection_strategy())->default_value(SBL::CADS::EMD_min_cost), "With connectivity constraints, edge selection:\n\t-- min-cost (default)\n\t-- first-found")
	("recursion-mode", boost::program_options::value<SBL::CADS::EMD_recursion_mode>(&EMD_CC_engine::get_recursion_mode())->default_value(SBL::CADS::EMD_refined), "With connectivity constraints, recursion mode:\n\t-- norec \n\t-- refined (default)\n\t-- coarse")
	("max-cost", boost::program_options::value<typename EMD_distance::FT>(&Self::s_max_cost)->default_value(0), "With connectivity constraints, set a manual maximum cost (works with recursion mode norec)")
	("symmetric-mode", boost::program_options::bool_switch(&Self::s_symmetric_mode)->default_value(false), "With connectivity constraints,  compute EMD-CC both ways (N.B: EMD is symmetric).")
	("dot-flow-threshold", boost::program_options::value<typename EMD_distance::FT>(&Self::s_flow_threshold_dot)->default_value(0, "0"), "Removes edges with smaller flow than the threhold from the dot file.");
      return options;
    }
    
    template <class ModuleTraits>
    typename T_Earth_mover_distance_module<ModuleTraits>::Vertices_container*&
    T_Earth_mover_distance_module<ModuleTraits>::
    get_source(void)
    {
      return this->m_source;
    }
    
    template <class ModuleTraits>
    typename T_Earth_mover_distance_module<ModuleTraits>::Vertices_container*&
    T_Earth_mover_distance_module<ModuleTraits>::
    get_demand(void)
    {
      return this->m_demand;
    }
    
    template <class ModuleTraits>
    const typename T_Earth_mover_distance_module<ModuleTraits>::Transportation_plans&
    T_Earth_mover_distance_module<ModuleTraits>::
    get_transportation_plans(void)const
    {
      return this->m_tplans;
    }

    template <class ModuleTraits>
    typename T_Earth_mover_distance_module<ModuleTraits>::Transportation_plans&
    T_Earth_mover_distance_module<ModuleTraits>::
    get_transportation_plans(void)
    {
      return this->m_tplans;
    }

    template <class ModuleTraits>
    void
    T_Earth_mover_distance_module<ModuleTraits>::
    run(unsigned verbose, std::ostream& out)
    {
      if(Self::s_with_cc_constraints)
	{
	  EMD_CC_engine::set_log(out);
	  EMD_CC_engine::set_verbose_mode(verbose);

	  EMD_CC_engine emd;
	  if(Self::s_max_cost > 0)
	    emd.set_max_cost(Self::s_max_cost);
	  this->m_tplans.cc = emd(*this->m_source, *this->m_demand);

	  if(Self::s_symmetric_mode)
	    this->m_tplans.cc_sym = emd(*this->m_demand, *this->m_source);
	}
      else
	{
	  EMD_WCC_engine::set_log(out);
	  EMD_WCC_engine::set_verbose_mode(verbose);
	  
	  EMD_WCC_engine emd;

	  this->m_tplans.wcc = emd(*this->m_source, *this->m_demand);
	  
	  Earth_mover_distance_checker::set_log(out);
	  Earth_mover_distance_checker::set_verbose_mode(verbose);
	  Earth_mover_distance_checker checker;
	  
	  if(Self::s_with_cc_checker)
	    checker(*this->m_source, *this->m_demand, this->m_tplans.wcc);
	    
	  if(Self::s_symmetric_mode)
	    {
	      this->m_tplans.wcc_sym = emd(*this->m_demand, *this->m_source);
	      if(Self::s_with_cc_checker)
		checker(*this->m_demand, *this->m_source, this->m_tplans.wcc_sym);
	    }
	}
    }

    template <class ModuleTraits>
    bool
    T_Earth_mover_distance_module<ModuleTraits>::
    is_runnable(void)const
    {
      return this->m_source != NULL && this->m_demand != NULL;
    }

    template <class ModuleTraits>
    void
    T_Earth_mover_distance_module<ModuleTraits>::
    statistics(std::ostream& out)
    {
      if(!Self::s_with_cc_constraints)
	{
	  out << "EMD without connectivity constraint..." << std::endl;
	  this->dump_transportation_plan(this->m_tplans.wcc, out);
	  if(Self::s_symmetric_mode)
	    {
	      out << "EMD without connectivity constraint, symmetric..." << std::endl;
	      this->dump_transportation_plan(this->m_tplans.wcc_sym, out);
	    }
	}
      else
	{
	  out << "EMD with connectivity constraints..." << std::endl;
	  this->dump_transportation_plan(this->m_tplans.cc, out);
	  if(Self::s_symmetric_mode)
	    {
	      out << "EMD with connectivity constraints, symmetric..." << std::endl;
	      this->dump_transportation_plan(this->m_tplans.cc_sym, out);
	    }
	}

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

      std::ostringstream oss;
      if(Self::s_with_cc_constraints)
	{
	  oss << "_with_cc_constraints_";
	  oss << "_algo_" << EMD_CC_engine::get_algorithm_type() << "_";
	  oss << "_edge_selection_" << EMD_CC_engine::get_edge_selection_strategy() << "_";
	  oss << "_recursion_" << EMD_CC_engine::get_recursion_mode() << "_";
	}

      if(Self::s_symmetric_mode)
	oss << "_symmetric_mode_";
      
      return oss.str();
    }

    template <class ModuleTraits>
    void
    T_Earth_mover_distance_module<ModuleTraits>::
    report(const std::string& prefix)
    {
      if(!Self::s_with_cc_constraints)
	{	
	  std::ofstream out((prefix + "_emd_engine.xml").c_str());
	  boost::archive::xml_oarchive* poa = new boost::archive::xml_oarchive(out);
	  *poa << boost::serialization::make_nvp("transportation_plan", this->m_tplans.wcc);
	  delete poa;
	  out.close();
	  this->print_transportation_plan_graph(prefix, this->m_tplans.wcc, false);
	  
	  if(Self::s_symmetric_mode)
	    {
	      std::ofstream out_sym((prefix + "_emd_engine_symmetric.xml").c_str());
	      boost::archive::xml_oarchive* poa_sym = new boost::archive::xml_oarchive(out_sym);
	      *poa_sym << boost::serialization::make_nvp("transportation_plan", this->m_tplans.wcc_sym);
	      delete poa_sym;
	      out_sym.close();
	      this->print_transportation_plan_graph(prefix, this->m_tplans.wcc_sym, true);
	    }
	}
      else 
	{
	  std::ofstream out((prefix + "_emd_engine.xml").c_str());
	  boost::archive::xml_oarchive* poa = new boost::archive::xml_oarchive(out);
	  *poa << boost::serialization::make_nvp("transportation_plan", this->m_tplans.cc);
	  delete poa;
	  out.close();
	  this->print_transportation_plan_graph(prefix, this->m_tplans.cc, false);

	  if(Self::s_symmetric_mode)
	    {
	      std::ofstream out_sym((prefix + "_emd_engine_symmetric.xml").c_str());
	      boost::archive::xml_oarchive* poa_sym = new boost::archive::xml_oarchive(out_sym);
	      *poa_sym << boost::serialization::make_nvp("transportation_plan", this->m_tplans.cc_sym);
	      delete poa_sym;
	      out_sym.close();
	      this->print_transportation_plan_graph(prefix, this->m_tplans.cc_sym, true);
	    }
	}
    }

    template <class ModuleTraits>
    template <class TransportationPlan>
    void
    T_Earth_mover_distance_module<ModuleTraits>::
    dump_transportation_plan(TransportationPlan& tplan, std::ostream& out)const
    {
      //tplan.dump(out);

      unsigned prec = out.precision();
      out << std::setprecision(5);
      out << std::endl << "Source flow: " << tplan.get_final_flow() << " / " << tplan.get_total_source() << " = " << tplan.get_percentage_of_used_flow() << std::endl;
      
      out << "Remaining demand: " << tplan.get_remaining_demand() << " / " << tplan.get_total_demand() << " = " << tplan.get_percentage_of_remaining_demand() << std::endl;
  
      out << "Ratio flow/demand: " << tplan.get_demand_flow_ratio() << std::endl;
      
      out << "Transportation cost (normalized): " << tplan.get_transportation_cost() << " / " << tplan.get_final_flow() << " = " << tplan.get_normalized_transportation_cost() << std::endl;
      out << std::setprecision(prec);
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


      std::map<Vertex_rep, Index_type> to_indices_source;
      unsigned i = 0;
      out << "subgraph cluster_source {" << std::endl;
      out << "label=\"source\"" << std::endl;
      for(Vertices_iterator it = EMD_vertices_accessor::vertices_begin(*this->m_source);
	  it != EMD_vertices_accessor::vertices_end(*this->m_source); it++, i++)
	{
	  out << "S" << i << ";" << std::endl;
	  to_indices_source.insert(std::make_pair(*it, i));
	}
      for(unsigned j = 0; j + 1 < i; j++)
	out << "S" << j << "--" << "S" << (j+1) << "[style=invis];" << std::endl;
      out << "}" << std::endl;


      std::map<typename EMD_vertices_accessor::Vertex_rep, unsigned> to_indices_demand;
      i = 0;
      out << "subgraph cluster_demand {" << std::endl;
      out << "label=\"demand\"" << std::endl;
      for(Vertices_iterator it = EMD_vertices_accessor::vertices_begin(*this->m_demand);
	  it != EMD_vertices_accessor::vertices_end(*this->m_demand); it++, i++)
	{
	  out << "T" << i << ";" << std::endl;
	  to_indices_demand.insert(std::make_pair(*it, i));
	}
      for(unsigned j = 0; j + 1 < i; j++)
	out << "T" << j << "--" << "T" << (j+1) << "[style=invis];" << std::endl;
      out << "}" << std::endl;

      out << std::setprecision(2);
      for(typename TransportationPlan::Edge_vv_to_flow::const_iterator 
	    it = tplan.get_edge_to_flow_map().begin();
	  it != tplan.get_edge_to_flow_map().end(); it++)
	
	if(Self::s_flow_threshold_dot <= it->second)
	  {
	    if(is_symmetric)
	      out << "S" << to_indices_source[it->first.second] << " -- "
		  << "T" << to_indices_demand[it->first.first] 
		  << "[constraint=false, style=dashed, label=\"("
		  << it->second << ", " <<  tplan.get_edge_to_cost_map()[it->first] << ")\"];" << std::endl;
	    else
	      out << "S" << to_indices_source[it->first.first] << " -- "
		  << "T" << to_indices_demand[it->first.second] 
		  << "[constraint=false, style=dashed, label=\"("
		  << it->second << ", " <<  tplan.get_edge_to_cost_map()[it->first] << ")\"];" << std::endl;
	  }
      
      out << "}" << std::endl;

      out.close();
    }

  }//end namespace Modules

}//end namespace SBL

#endif
