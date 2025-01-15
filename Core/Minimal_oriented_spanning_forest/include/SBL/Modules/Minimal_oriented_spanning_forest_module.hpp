// Copyright (c) 2008-2014 Inria Sophia Antipolis - Méditerranée (France).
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
//                
//                
#ifndef _SBL_MODULES_MINIMAL_ORIENTED_SPANNING_FOREST_MODULE_HPP_
#define _SBL_MODULES_MINIMAL_ORIENTED_SPANNING_FOREST_MODULE_HPP_

/**
   \file Minimal_oriented_spanning_forest_module.hpp

   \brief Module building the minimal spanning forest of a weighted bipartite graph.

   \author Frederic Cazals and Tom Dreyfus

   \details 

   <b>Namespace</b>: Modules\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :

 */

#ifndef _SBL_GT_NN_LINEAR_SCAN_HPP_
#include <SBL/GT/NN_linear_scan.hpp>
#endif

#ifndef _SBL_MODULES_MODULE_BASE_HPP_
#include <SBL/Modules/Module_base.hpp>
#endif

#ifndef _BOOST_PROGRESS_HPP_
#define _BOOST_PROGRESS_HPP_
#include <boost/timer/progress_display.hpp>
#endif

namespace SBL
{

  namespace Modules
  {

    //List of classes
    template <class ModuleTraits, class SpatialSearchEngine> class T_Minimal_oriented_spanning_forest_module;

    /**
       \sbl_add_module{Minimal_oriented_spanning_forest,T_Minimal_oritend_spanning_forest_module,
       Module building the minimal spanning forest of a weighted bipartite graph,
       Module building the minimal spanning forest of a weighted bipartite graph
       \details It takes as input two databases of search engines and builds the MSF of the bipartite graph from these databases.      

       \tparam ModuleTraits Traits class defining the types
       T_Minimal_oriented_spanning_forest_module::Distance and 
       T_Minimal_oriented_spanning_forest_module::Bipartite_graph.
       }
    */
    template <class ModuleTraits, class SpatialSearchEngine = SBL::GT::T_NN_linear_scan<typename ModuleTraits::Distance> >
    class T_Minimal_oriented_spanning_forest_module : public SBL::Modules::Module_base
    {

      //Types

    public:

      typedef T_Minimal_oriented_spanning_forest_module<ModuleTraits, SpatialSearchEngine> Self;

      typedef SBL::Modules::Module_base                                           Base;

      //! \name Traits Requirements
      //! @{

    public:

      //! \brief Spatial search engine type
      typedef SpatialSearchEngine                                               Spatial_search_engine;

      //! \brief Graph from which the MSF is computed
      typedef typename ModuleTraits::Bipartite_graph                            Bipartite_graph;

      //! \brief Distance between two input points
      typedef typename ModuleTraits::Distance                                   Distance;

      //! Distance number type that is returned.
      typedef typename Distance::FT                                             FT;

      typedef typename boost::graph_traits<Bipartite_graph>::vertex_descriptor  Vertex;

      typedef typename boost::graph_traits<Bipartite_graph>::edge_descriptor    Edge;

      typedef typename boost::graph_traits<Bipartite_graph>::edge_iterator      Edge_iterator;

      //! @}
      //! \name Attributes
      //! @{

    private:

      //! Input source database
      Spatial_search_engine*                            m_source;

      //! Input target database
      Spatial_search_engine*                            m_target;

      //! Output Bipartite graph
      Bipartite_graph                                   m_bipartite;

      //! \cond INTERNAL_PUBLIC_METHODS

      //! @}
      //! \name Constructors / Destructors
      //! @{
    
    public:
  
      //! Constructs the module with default parameters, and no input / output..
      inline T_Minimal_oriented_spanning_forest_module(void);
  
      //! Constructs the module by cloning the parameters but not the input / output.
      inline T_Minimal_oriented_spanning_forest_module(const Self& other);

      //! Destructs the \sbl_eql{\alpha}-complex.
      inline ~T_Minimal_oriented_spanning_forest_module(void);

      //! \endcond

      //! @}
      //! \name Input Accessors
      //! @{
    
    public:

      inline Spatial_search_engine*& get_source(void);

      inline Spatial_search_engine*& get_target(void);

      //! @}
      //! \name Output Accessors
      //! @{
    
    public:

      //! Reference to the spatial search engine.
      inline Bipartite_graph& get_bipartite_graph(void);

      //! @}
      //! \name Mandatory Requirements
      //! @{
    
    public:

      //! \copydoc SBL::Modules::Module_base::run
      inline void run(unsigned verbose, std::ostream& out) override;

      //! \copydoc SBL::Modules::Module_base::is_runnable
      inline bool is_runnable(void) const override;

      //! \copydoc SBL::Modules::Module_base::statistics
      inline void statistics(std::ostream& out) override;

      //! \copydoc SBL::Modules::Module_base::clone
      inline Self* clone(void)const;

      //! \copydoc SBL::Modules::Module_base::get_name
      inline std::string get_name(void) const override;

      //! @}
      //! \name Optional Requirements
      //! @{
    
    public:

      //! \copydoc SBL::Modules::Module_base::check_options
      inline bool check_options(std::string& message) const override;

      //! \copydoc SBL::Modules::Module_base::get_output_prefix
      inline std::string get_output_prefix(void) const override;

      //! \copydoc SBL::Modules::Module_base::report
      inline void report(const std::string& prefix) override;

      //! @}

    };//end class T_Minimal_oriented_spanning_forest_module
  
    //Implementation

    //! \cond INTERNAL_PUBLIC_METHODS
    
    template <class ModuleTraits, class SpatialSearchEngine>
    T_Minimal_oriented_spanning_forest_module<ModuleTraits, SpatialSearchEngine>::
    T_Minimal_oriented_spanning_forest_module(void)
      : Base(),
	m_source(NULL),
	m_target(NULL)
    {
    }

    template <class ModuleTraits, class SpatialSearchEngine>
    T_Minimal_oriented_spanning_forest_module<ModuleTraits, SpatialSearchEngine>::
    T_Minimal_oriented_spanning_forest_module(const Self& other)
      : Base(),
	m_source(other.m_source),
	m_target(other.m_target)
    {
    }
  
    template <class ModuleTraits, class SpatialSearchEngine>
    T_Minimal_oriented_spanning_forest_module<ModuleTraits, SpatialSearchEngine>::
    ~T_Minimal_oriented_spanning_forest_module(void)
    {
    }

    //! \endcond

    template <class ModuleTraits, class SpatialSearchEngine>
    typename T_Minimal_oriented_spanning_forest_module<ModuleTraits, SpatialSearchEngine>::Spatial_search_engine*&
    T_Minimal_oriented_spanning_forest_module<ModuleTraits, SpatialSearchEngine>::
    get_source(void)
    {
      return this->m_source;
    }

    template <class ModuleTraits, class SpatialSearchEngine>
    typename T_Minimal_oriented_spanning_forest_module<ModuleTraits, SpatialSearchEngine>::Spatial_search_engine*&
    T_Minimal_oriented_spanning_forest_module<ModuleTraits, SpatialSearchEngine>::
    get_target(void)
    {
      return this->m_target;
    }

    template <class ModuleTraits, class SpatialSearchEngine>
    typename T_Minimal_oriented_spanning_forest_module<ModuleTraits, SpatialSearchEngine>::Bipartite_graph&
    T_Minimal_oriented_spanning_forest_module<ModuleTraits, SpatialSearchEngine>::
    get_bipartite_graph(void)
    {
      return this->m_bipartite;
    }

    template <class ModuleTraits, class SpatialSearchEngine>
    void
    T_Minimal_oriented_spanning_forest_module<ModuleTraits, SpatialSearchEngine>::
    run(unsigned verbose, std::ostream& out)
    {
      for(unsigned i = 0; i < this->m_source->get_number_of_points(); i++)
	boost::add_vertex(i, this->m_bipartite);
      for(unsigned i = 0; i < this->m_target->get_number_of_points(); i++)
	boost::add_vertex(i, this->m_bipartite);
      
      boost::timer::progress_display* show_progress_1 = NULL;
      if(verbose)
	{
	  out << "Computing nearest neighbors of sources..." << std::endl;
	  show_progress_1 = new boost::timer::progress_display(this->m_source->get_number_of_points(), out);
	}
      
      for(unsigned i = 0; i < this->m_source->get_number_of_points(); i++)
	{
	  int j = this->m_target->get_nearest_neighbor(this->m_source->get_point(i), true);
	  std::pair<Edge, bool> e = boost::edge(i, j + this->m_source->get_number_of_points(), this->m_bipartite);
	  if(!e.second)
	    {
	      e = boost::add_edge(i, j + this->m_source->get_number_of_points(), this->m_bipartite);
	      boost::put(boost::edge_weight, this->m_bipartite, e.first, this->m_source->get_distance(this->m_source->get_point(i), this->m_target->get_point(j)));
	    }
	  if(show_progress_1 != NULL)
	    ++(*show_progress_1);
	}
      if(show_progress_1 != NULL)
	delete show_progress_1;
      
      boost::timer::progress_display* show_progress_2 = NULL;
      if(verbose)
	{
	  out << "Computing nearest neighbors of targets..." << std::endl;
	  show_progress_2 = new boost::timer::progress_display(this->m_target->get_number_of_points(), out);
	}
      
      for(unsigned j = 0; j < this->m_target->get_number_of_points(); j++)
	{
	  int i = this->m_source->get_nearest_neighbor(this->m_target->get_point(j), true);
	  std::pair<Edge, bool> e = boost::edge(j + this->m_source->get_number_of_points(), i, this->m_bipartite);
	  if(!e.second)
	    {
	      e = boost::add_edge(j + this->m_source->get_number_of_points(), i, this->m_bipartite);
	      boost::put(boost::edge_weight, this->m_bipartite, e.first, this->m_target->get_distance(this->m_target->get_point(j), this->m_source->get_point(i)));
	    }
	  if(show_progress_2 != NULL)
	    ++(*show_progress_2);
	}
      if(show_progress_2 != NULL)
	delete show_progress_2;
    }

    template <class ModuleTraits, class SpatialSearchEngine>
    bool
    T_Minimal_oriented_spanning_forest_module<ModuleTraits, SpatialSearchEngine>::
    is_runnable(void)const
    {
      return true;
    }

    template <class ModuleTraits, class SpatialSearchEngine>
    void
    T_Minimal_oriented_spanning_forest_module<ModuleTraits, SpatialSearchEngine>::
    statistics(std::ostream& out)
    {
      //Number of points with multi match, in both senses
      std::multiset<Vertex> vertices;

      for(Edge_iterator it = boost::edges(this->m_bipartite).first; it != boost::edges(this->m_bipartite).second; it++)
	vertices.insert(boost::target(*it, this->m_bipartite));

      std::map<unsigned, unsigned> nb_match_to_nb_vertices_source;
      std::map<unsigned, unsigned> nb_match_to_nb_vertices_target;

      for(typename std::multiset<Vertex>::const_iterator it = vertices.begin(); it != vertices.end(); it = vertices.upper_bound(*it))
	{
	  unsigned nb_match = vertices.count(*it);
	  if(*it < this->m_source->get_number_of_points())
	    {
	      if(nb_match_to_nb_vertices_source.find(nb_match) == nb_match_to_nb_vertices_source.end())
		nb_match_to_nb_vertices_source[nb_match] = 0;
	      nb_match_to_nb_vertices_source[nb_match]++;
	    }
	  else
	    {
	      if(nb_match_to_nb_vertices_target.find(nb_match) == nb_match_to_nb_vertices_target.end())
		nb_match_to_nb_vertices_target[nb_match] = 0;
	      nb_match_to_nb_vertices_target[nb_match]++;
	    }
	}
	
      out << "-- Number of source vertices with n ingoing edges (#ingoing edges, #vertices):";
      for(typename std::map<unsigned, unsigned>::const_iterator
	    it = nb_match_to_nb_vertices_source.begin(); it != nb_match_to_nb_vertices_source.end(); it++)
	out << " (" << (*it).first << ", " << (*it).second << ")";
      out << std::endl;
	
      out << "-- Number of target vertices with n ingoing edges (#ingoing edges, #vertices):";
      for(typename std::map<unsigned, unsigned>::const_iterator
	    it = nb_match_to_nb_vertices_target.begin(); it != nb_match_to_nb_vertices_target.end(); it++)
	out << " (" << (*it).first << ", " << (*it).second << ")";
      out << std::endl;
      
      //Base statistics on weights over edges in one sense, and in the other sense:

      FT min = 0;
      FT max = 0;
      FT sum = 0;
      for(Edge_iterator it = boost::edges(this->m_bipartite).first; it != boost::edges(this->m_bipartite).second; it++)
	if(boost::source(*it, this->m_bipartite) < this->m_source->get_number_of_points())
	  {
	    if(it == boost::edges(this->m_bipartite).first || min > boost::get(boost::edge_weight, this->m_bipartite, *it))
	      min = boost::get(boost::edge_weight, this->m_bipartite, *it);
	    if(it == boost::edges(this->m_bipartite).first || max < boost::get(boost::edge_weight, this->m_bipartite, *it))
	      max = boost::get(boost::edge_weight, this->m_bipartite, *it);
	    sum += boost::get(boost::edge_weight, this->m_bipartite, *it);
	  }
      out << "-- Statistics on distances from source (sum, mean, min, max): (" <<sum << ", " << sum/this->m_source->get_number_of_points() << ", " << min << ", " << max << ")" << std::endl;

      min = 0;
      max = 0;
      sum = 0;
      for(Edge_iterator it = boost::edges(this->m_bipartite).first; it != boost::edges(this->m_bipartite).second; it++)
	if(boost::source(*it, this->m_bipartite) >= this->m_source->get_number_of_points())
	  {
	    if(it == boost::edges(this->m_bipartite).first || min > boost::get(boost::edge_weight, this->m_bipartite, *it))
	      min = boost::get(boost::edge_weight, this->m_bipartite, *it);
	    if(it == boost::edges(this->m_bipartite).first || max < boost::get(boost::edge_weight, this->m_bipartite, *it))
	      max = boost::get(boost::edge_weight, this->m_bipartite, *it);
	    sum += boost::get(boost::edge_weight, this->m_bipartite, *it);
	  }
      out << "-- Statistics on distances from target (sum, mean, min, max): (" <<sum << ", " << sum/this->m_target->get_number_of_points() << ", " << min << ", " << max << ")" << std::endl;
    }

    template <class ModuleTraits, class SpatialSearchEngine>
    T_Minimal_oriented_spanning_forest_module<ModuleTraits, SpatialSearchEngine>*
    T_Minimal_oriented_spanning_forest_module<ModuleTraits, SpatialSearchEngine>::
    clone(void)const
    {
      return new Self(*this);
    }

    template <class ModuleTraits, class SpatialSearchEngine>
    std::string
    T_Minimal_oriented_spanning_forest_module<ModuleTraits, SpatialSearchEngine>::
    get_name(void)const
    {
      return "Minimal_oriented_spanning_forest";
    }

    template <class ModuleTraits, class SpatialSearchEngine>
    bool
    T_Minimal_oriented_spanning_forest_module<ModuleTraits, SpatialSearchEngine>::
    check_options(std::string& message)const
    {
      return Base::check_options(message);
    }

    template <class ModuleTraits, class SpatialSearchEngine>
    std::string
    T_Minimal_oriented_spanning_forest_module<ModuleTraits, SpatialSearchEngine>::
    get_output_prefix(void)const
    {
      return "";
    }

    template <class ModuleTraits, class SpatialSearchEngine>
    void
    T_Minimal_oriented_spanning_forest_module<ModuleTraits, SpatialSearchEngine>::
    report(const std::string& prefix)
    {
      std::ofstream out((prefix + "_msf.txt").c_str());

      for(Edge_iterator it = boost::edges(this->m_bipartite).first; it != boost::edges(this->m_bipartite).second; it++)
	out << boost::source(*it, this->m_bipartite) << " " << boost::target(*it, this->m_bipartite) << " " << boost::get(boost::edge_weight, this->m_bipartite, *it) << std::endl;
      
      out.close();
    }

  }//end namespace Modules

}//end namespace SBL

#endif
