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
//                 Christine Roth <christine.roth@inria.fr>
//                
//

#ifndef _CONFORMATIONAL_ENSEMBLE_MINIMAL_SPANNING_FOREST_MODULE_HPP_
#define _CONFORMATIONAL_ENSEMBLE_MINIMAL_SPANNING_FOREST_MODULE_HPP_

/**
   \file Conformational_ensemble_minimal_spanning_forest_module.hpp

   \brief Module for comparing two conformation ensembles using Boruvska algorithm for minima spanning forest

   \author Frederic Cazals and Tom Dreyfus and Christine Roth

*/


#ifndef _SBL_MODULES_MODULE_BASE_HPP_
#include <SBL/Modules/Module_base.hpp>
#endif

#ifndef _SBL_CADS_MINIMAL_SPANNING_FOREST_BORUVKA_HPP_
#include <SBL/CADS/Minimal_spanning_forest_Boruvka.hpp>
#endif

#ifndef _BOOST_PROGRESS_HPP_
#define _BOOST_PROGRESS_HPP_
#include <boost/progress.hpp>
#endif

namespace SBL
{
  namespace Modules
  {

    //List of classes
    template<class ModuleTraits>
    class T_Conformational_ensemble_minimal_spanning_forest_module;

    /**
       \sbl_add_package_internal_class{Conformational_ensemble_comparison, 

       \class T_Conformational_ensemble_minimal_spanning_forest_module

       \brief  Module for comparing two conformation ensembles using Boruvska algorithm for minima spanning forest

       \details Module for comparing two conformation ensembles using Boruvska algorithm for minima spanning forest

       \tparam ModuleTraits Traits class defining the type Conformation representing a sample point\, and the type Distance that is a functor computing the distance between two conformations.
       }

    */
    template<class ModuleTraits>
    class T_Conformational_ensemble_minimal_spanning_forest_module: public SBL::Modules::Module_base
    {

    public:

      typedef T_Conformational_ensemble_minimal_spanning_forest_module<ModuleTraits>      Self;

      typedef SBL::Modules::Module_base                                                Base;

      typedef typename ModuleTraits::Conformation                                      Conformation;

      typedef typename ModuleTraits::Distance                                          Distance;

      typedef typename Distance::FT                                                    FT;
      
      typedef boost::adjacency_list<boost::vecS, boost::vecS, boost::undirectedS, 
				    int, 
				    boost::property<boost::edge_weight_t, FT> >        Graph;

      typedef typename boost::graph_traits<Graph>::vertex_descriptor                   Vertex;

      typedef typename boost::graph_traits<Graph>::edge_descriptor                     Edge;

      typedef SBL::CADS::T_Minimal_spanning_forest_Boruvka<Graph>                      MSF_builder;
  
      //! \name Attributes
      //! @{

    private:

      std::vector<Conformation>*                m_source;

      std::vector<Conformation>*                m_target;

      //! Bipartite graph for MSF calculations
      Graph                                     m_bipartite;

      //! Collection of edges of a minimal spaning forest of the bipartite graph
      std::vector<Edge>                         m_msf;

      //! @}
      //! \name Constructors / Destructors
      //! @{

    public:

      // Third, re-implement the required functions, which are virtual in the base class

      //Construction by initializing the Base class: there is no argument given to
      //the constructor of the base class, meaning that there is no command line option associated to this module
      inline T_Conformational_ensemble_minimal_spanning_forest_module(void);

      inline T_Conformational_ensemble_minimal_spanning_forest_module(const Self& other);

      //! @}
      //! \name Input Accessors
      //! @{
    
    public:

      inline std::vector<Conformation>*& get_source(void);

      inline std::vector<Conformation>*& get_target(void);

      //! @}
      //! \name Mandatory Requirements
      //! @{
    
    public:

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

      inline void report(const std::string& prefix);

      //! @}
      //! \name Serialization
      //! @{    
    
    public:

      //! @}
      //! \name Internal Methods
      //! @{    
    
    private:

      template <class InputIterator1, class InputIterator2>
      inline void compute_msf(InputIterator1 begin1, InputIterator1 end1,
			      InputIterator2 begin2, InputIterator2 end2,
			      unsigned verbose, std::ostream& log);

      //! @}

    };//end T_Conformational_ensemble_minimal_spanning_forest_module

    //Implementation
  
    template<class ModuleTraits>
    T_Conformational_ensemble_minimal_spanning_forest_module<ModuleTraits>::
    T_Conformational_ensemble_minimal_spanning_forest_module(void)  
      : Base(),
	m_source(NULL),
	m_target(NULL)
    {
    }
  
    template<class ModuleTraits>
    T_Conformational_ensemble_minimal_spanning_forest_module<ModuleTraits>::
    T_Conformational_ensemble_minimal_spanning_forest_module(const Self& other)  
      : Base(),
	m_source(other.m_source),
	m_target(other.m_target)
    {
    }
  
    template<class ModuleTraits>
    std::vector<typename T_Conformational_ensemble_minimal_spanning_forest_module<ModuleTraits>::Conformation>*&
    T_Conformational_ensemble_minimal_spanning_forest_module<ModuleTraits>::
    get_source(void)
    {
      return this->m_source;
    }
  
    template<class ModuleTraits>
    std::vector<typename T_Conformational_ensemble_minimal_spanning_forest_module<ModuleTraits>::Conformation>*&
    T_Conformational_ensemble_minimal_spanning_forest_module<ModuleTraits>::
    get_target(void)
    {
      return this->m_target;
    }
  
    template<class ModuleTraits>
    void
    T_Conformational_ensemble_minimal_spanning_forest_module<ModuleTraits>::
    run(unsigned verbose, std::ostream& out)
    {
      assert(this->m_source != NULL && this->m_target != NULL);
      this->m_msf.clear();

      this->compute_msf(this->m_source->begin(), this->m_source->end(),
			this->m_target->begin(), this->m_target->end(), verbose, out);
    }
  
    template<class ModuleTraits>
    bool
    T_Conformational_ensemble_minimal_spanning_forest_module<ModuleTraits>::
    is_runnable(void)const
    {
      return true;
    }
  
    template<class ModuleTraits>
    void
    T_Conformational_ensemble_minimal_spanning_forest_module<ModuleTraits>::
    statistics(std::ostream& out)
    {
      //Number of conformations with multi match, in both senses
      std::multiset<Vertex> vertices;

      for(unsigned i = 0; i < this->m_msf.size(); i++)
	vertices.insert(boost::target(this->m_msf[i], this->m_bipartite));

      std::map<unsigned, unsigned> nb_match_to_nb_vertices_source;
      std::map<unsigned, unsigned> nb_match_to_nb_vertices_target;

      for(typename std::multiset<Vertex>::const_iterator it = vertices.begin(); it != vertices.end(); it = vertices.upper_bound(*it))
	{
	  unsigned nb_match = vertices.count(*it);
	  if(*it < this->m_source->size())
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
	for(unsigned i = 0; i < this->m_msf.size(); i++)
	  if(boost::source(this->m_msf[i], this->m_bipartite) < this->m_source->size())
	    {
	      if(i == 0 || min > boost::get(boost::edge_weight, this->m_bipartite, this->m_msf[i]))
		min = boost::get(boost::edge_weight, this->m_bipartite, this->m_msf[i]);
	      if(i == 0 || max < boost::get(boost::edge_weight, this->m_bipartite, this->m_msf[i]))
		max = boost::get(boost::edge_weight, this->m_bipartite, this->m_msf[i]);
	      sum += boost::get(boost::edge_weight, this->m_bipartite, this->m_msf[i]);
	    }
	out << "-- Statistics on distances from source (sum, mean, min, max): (" <<sum << ", " << sum/this->m_source->size() << ", " << min << ", " << max << ")" << std::endl;

	min = 0;
	max = 0;
	sum = 0;
	for(unsigned i = 0; i < this->m_msf.size(); i++)
	  if(boost::source(this->m_msf[i], this->m_bipartite) >= this->m_source->size())
	    {
	      if(i == 0 || min > boost::get(boost::edge_weight, this->m_bipartite, this->m_msf[i]))
		min = boost::get(boost::edge_weight, this->m_bipartite, this->m_msf[i]);
	      if(i == 0 || max < boost::get(boost::edge_weight, this->m_bipartite, this->m_msf[i]))
		max = boost::get(boost::edge_weight, this->m_bipartite, this->m_msf[i]);
	      sum += boost::get(boost::edge_weight, this->m_bipartite, this->m_msf[i]);
	    }
	out << "-- Statistics on distances from target (sum, mean, min, max): (" <<sum << ", " << sum/this->m_target->size() << ", " << min << ", " << max << ")" << std::endl;
	      
    }
  
    template<class ModuleTraits>
    T_Conformational_ensemble_minimal_spanning_forest_module<ModuleTraits>*
    T_Conformational_ensemble_minimal_spanning_forest_module<ModuleTraits>::
    clone(void)const
    {
      return new Self(*this);
    }
  
    template<class ModuleTraits>
    std::string
    T_Conformational_ensemble_minimal_spanning_forest_module<ModuleTraits>::
    get_name(void)const
    {
      return "SBL::Modules::T_Conformational_ensemble_minimal_spanning_forest_module";
    }

    template<class ModuleTraits>
    std::string
    T_Conformational_ensemble_minimal_spanning_forest_module<ModuleTraits>::
    get_output_prefix(void)const
    {
      return Base::get_output_prefix();
    }    
  
    template<class ModuleTraits>
    void
    T_Conformational_ensemble_minimal_spanning_forest_module<ModuleTraits>::
    report(const std::string& prefix)
    {
      std::ofstream out((prefix + "_msf.txt").c_str());

      for(unsigned i = 0; i < this->m_msf.size(); i++)
	out << boost::source(this->m_msf[i], this->m_bipartite) << " " << boost::target(this->m_msf[i], this->m_bipartite) << " " << boost::get(boost::edge_weight, this->m_bipartite, this->m_msf[i]) << std::endl;
      
      out.close();
      
    }

    template<class ModuleTraits>
    template <class InputIterator1, class InputIterator2>
    void
    T_Conformational_ensemble_minimal_spanning_forest_module<ModuleTraits>::
    compute_msf(InputIterator1 begin1, InputIterator1 end1,
		InputIterator2 begin2, InputIterator2 end2, unsigned verbose, std::ostream& log)
    {
      for(InputIterator1 it = begin1; it != end1; it++)
	boost::add_vertex(this->m_bipartite);
      unsigned nb_vertices_1 = boost::num_vertices(this->m_bipartite);
      for(InputIterator2 it = begin2; it != end2; it++)
	boost::add_vertex(this->m_bipartite);
      
      Distance lrmsd;
      std::vector<std::vector<double> > lrmsd_map;
      boost::progress_display* show_progress_1 = NULL;
      if(verbose)
	{
	  log << "Computing pairwise distances..." << std::endl;
	  show_progress_1 = new boost::progress_display(std::distance(begin1, end1)*std::distance(begin2, end2), log);
	}
      
      unsigned i_1 = 0; 
      for(InputIterator1 it = begin1; it != end1; it++, i_1++)
	{
	  unsigned i_2 = nb_vertices_1; 
	  for(InputIterator2 jt = begin2; jt != end2; jt++, i_2++)
	    {
	      Edge e = boost::add_edge(i_1, i_2, this->m_bipartite).first;
	      boost::put(boost::edge_weight, this->m_bipartite, e, lrmsd(*it, *jt));
	    }
	}

      if(verbose)
	log << "Computing Minimal Spanning Forest..." << std::endl;
      
      MSF_builder builder;
      builder(this->m_bipartite, std::inserter(this->m_msf, this->m_msf.begin()));

    }
        
  }//end namespace Modules
  
}//end namespace SBL



#endif
