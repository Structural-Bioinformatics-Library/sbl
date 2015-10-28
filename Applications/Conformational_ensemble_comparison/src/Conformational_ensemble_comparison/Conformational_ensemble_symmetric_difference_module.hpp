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

#ifndef _CONFORMATIONAL_ENSEMBLE_SYMMETRIC_DIFFERENCE_MODULE_HPP_
#define _CONFORMATIONAL_ENSEMBLE_SYMMETRIC_DIFFERENCE_MODULE_HPP_

/**
   \file Conformational_ensemble_symmetric_difference_module.hpp

   \brief Module for comparing two conformation ensembles w.r.t an input distance between conformations.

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
    class T_Conformational_ensemble_symmetric_difference_module;

    /**
       \sbl_add_package_internal_class{Conformational_ensemble_comparison, 

       \class T_Conformational_ensemble_symmetric_difference_module

       \brief  Module for comparing two conformation ensembles w.r.t an input distance between conformations.

       \details  Module for comparing two conformation ensembles w.r.t an input distance between conformations.

       \tparam ModuleTraits Trais class defining the type Conformation representing a sample point\, and the type Distance that is a functor computing the distance between two conformations.
       }

    */
    template<class ModuleTraits>
    class T_Conformational_ensemble_symmetric_difference_module: public SBL::Modules::Module_base
    {

    public:

      typedef T_Conformational_ensemble_symmetric_difference_module<ModuleTraits>      Self;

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

      //! Output matches
      std::set<std::pair<unsigned, unsigned> >  m_matches;

      //! Bipartite graph for MSF calculations
      Graph                                     m_bipartite;

      //! Collection of edges of a minimal spaning forest of the bipartite graph
      std::vector<Edge>                         m_msf;
      
      //! Parameter controlling the error on the matching of two conformations.
      static double                             s_epsilon;
      
      static bool                               s_use_msf;

      //! @}
      //! \name Constructors / Destructors
      //! @{

    public:

      // Third, re-implement the required functions, which are virtual in the base class

      //Construction by initializing the Base class: there is no argument given to
      //the constructor of the base class, meaning that there is no command line option associated to this module
      inline T_Conformational_ensemble_symmetric_difference_module(void);

      inline T_Conformational_ensemble_symmetric_difference_module(const Self& other);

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

      inline void report(const std::string& prefix);

      //! @}
      //! \name Serialization
      //! @{    
    
    public:

      //! @}
      //! \name Internal Methods
      //! @{    
    
    private:

      template <class InputIterator1, class InputIterator2, class OutputIterator>
      inline OutputIterator collect_common_conformations(InputIterator1 begin1, InputIterator1 end1,
							 InputIterator2 begin2, InputIterator2 end2,
							 OutputIterator out, unsigned verbose, std::ostream& log);

      //! @}

    };//end T_Conformational_ensemble_symmetric_difference_module

    //Implementation

    template<class ModuleTraits>
    double T_Conformational_ensemble_symmetric_difference_module<ModuleTraits>::s_epsilon = 0.00001;

    template<class ModuleTraits>
    bool T_Conformational_ensemble_symmetric_difference_module<ModuleTraits>::s_use_msf = false;
  
    template<class ModuleTraits>
    T_Conformational_ensemble_symmetric_difference_module<ModuleTraits>::
    T_Conformational_ensemble_symmetric_difference_module(void)  
      : Base(),
	m_source(NULL),
	m_target(NULL)
    {
    }
  
    template<class ModuleTraits>
    T_Conformational_ensemble_symmetric_difference_module<ModuleTraits>::
    T_Conformational_ensemble_symmetric_difference_module(const Self& other)  
      : Base(),
	m_source(other.m_source),
	m_target(other.m_target)
    {
    }
  
    template<class ModuleTraits>
    std::vector<typename T_Conformational_ensemble_symmetric_difference_module<ModuleTraits>::Conformation>*&
    T_Conformational_ensemble_symmetric_difference_module<ModuleTraits>::
    get_source(void)
    {
      return this->m_source;
    }
  
    template<class ModuleTraits>
    std::vector<typename T_Conformational_ensemble_symmetric_difference_module<ModuleTraits>::Conformation>*&
    T_Conformational_ensemble_symmetric_difference_module<ModuleTraits>::
    get_target(void)
    {
      return this->m_target;
    }
  
    template<class ModuleTraits>
    boost::program_options::options_description
    T_Conformational_ensemble_symmetric_difference_module<ModuleTraits>::
    add_options(void)const
    {
      boost::program_options::options_description options("Symmetric Difference");
      options.add_options()
	("identity-threshold", boost::program_options::value<double>(&Self::s_epsilon)->default_value(0.00001), "Threshold below which two conformations are considered identical for the considered distance (e.g. least-RMSD).")
	("use-msf", boost::program_options::value<bool>(&Self::s_use_msf)->default_value(false)->implicit_value(true), "Use Minimal Spanning Forest algorithm for comparing the two ensembles.");
      return options;
    }
  
    template<class ModuleTraits>
    void
    T_Conformational_ensemble_symmetric_difference_module<ModuleTraits>::
    run(unsigned verbose, std::ostream& out)
    {
      assert(this->m_source != NULL && this->m_target != NULL);
      this->m_matches.clear();

      this->collect_common_conformations(this->m_source->begin(), this->m_source->end(),
					 this->m_target->begin(), this->m_target->end(),
					 std::inserter(this->m_matches, this->m_matches.begin()), verbose, out);
    }
  
    template<class ModuleTraits>
    bool
    T_Conformational_ensemble_symmetric_difference_module<ModuleTraits>::
    is_runnable(void)const
    {
      return true;
    }
  
    template<class ModuleTraits>
    void
    T_Conformational_ensemble_symmetric_difference_module<ModuleTraits>::
    statistics(std::ostream& out)
    {
      std::set<unsigned> first_indices;
      std::set<unsigned> second_indices;
      for(typename std::set<std::pair<unsigned, unsigned> >::const_iterator
	    it = this->m_matches.begin(); it != this->m_matches.end(); it++)
	{
	  first_indices.insert(it->first);
	  second_indices.insert(it->second);
	}

      out << "-- " << std::min(first_indices.size(), second_indices.size()) << " common conformations."<< std::endl;
      out << "-- " << first_indices.size() << " conformations in first found in second ensemble."<< std::endl;
      out << "-- " << second_indices.size() << " conformations in second found in first ensemble."<< std::endl;      
    }
  
    template<class ModuleTraits>
    T_Conformational_ensemble_symmetric_difference_module<ModuleTraits>*
    T_Conformational_ensemble_symmetric_difference_module<ModuleTraits>::
    clone(void)const
    {
      return new Self(*this);
    }
  
    template<class ModuleTraits>
    std::string
    T_Conformational_ensemble_symmetric_difference_module<ModuleTraits>::
    get_name(void)const
    {
      return "SBL::Modules::T_Conformational_ensemble_symmetric_difference_module";
    }

    template<class ModuleTraits>
    std::string
    T_Conformational_ensemble_symmetric_difference_module<ModuleTraits>::
    get_output_prefix(void)const
    {
      return Base::get_output_prefix();
    }    
  
    template<class ModuleTraits>
    void
    T_Conformational_ensemble_symmetric_difference_module<ModuleTraits>::
    report(const std::string& prefix)
    {
      std::ofstream out((prefix + "_common_conformations.txt").c_str());

      for(typename std::set<std::pair<unsigned, unsigned> >::const_iterator
	    it = this->m_matches.begin(); it != this->m_matches.end(); it++)
	out << (*it).first << " " << (*it).second << std::endl;
      out.close();
      
    }

    template<class ModuleTraits>
    template <class InputIterator1, class InputIterator2, class OutputIterator>
    OutputIterator 
    T_Conformational_ensemble_symmetric_difference_module<ModuleTraits>::
    collect_common_conformations(InputIterator1 begin1, InputIterator1 end1,
				 InputIterator2 begin2, InputIterator2 end2,
				 OutputIterator out, unsigned verbose, std::ostream& log)
    {
      unsigned nb_vertices_1 = 0;
      unsigned nb_vertices_2 = 0;
      if(Self::s_use_msf)
	{
	  for(InputIterator1 it = begin1; it != end1; it++)
	    boost::add_vertex(this->m_bipartite);
	  nb_vertices_1 = boost::num_vertices(this->m_bipartite);
	  for(InputIterator2 it = begin2; it != end2; it++)
	    boost::add_vertex(this->m_bipartite);
	  nb_vertices_2 = boost::num_vertices(this->m_bipartite) - nb_vertices_1;
	}
      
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
	  lrmsd_map.push_back(std::vector<double>());
	  unsigned i_2 = nb_vertices_1; 
	  for(InputIterator2 jt = begin2; jt != end2; jt++, i_2++)
	    {
	      lrmsd_map.back().push_back(lrmsd(*it, *jt));
	      if(verbose)
		++(*show_progress_1);
	      if(Self::s_use_msf)
		{
		  Edge e = boost::add_edge(i_1, i_2, this->m_bipartite).first;
		  boost::put(boost::edge_weight, this->m_bipartite, e, lrmsd_map.back().back());
		}
	    }
	}

      if(Self::s_use_msf)
	{
	  if(verbose)
	    log << "Computing Minimal Spanning Forest..." << std::endl;
	  MSF_builder builder;
	  builder(this->m_bipartite, std::inserter(this->m_msf, this->m_msf.begin()));

	  for(unsigned i = 0; i < this->m_msf.size(); i++)
	    if(boost::get(boost::edge_weight, this->m_bipartite, this->m_msf[i])  < Self::s_epsilon)
	      {
		unsigned source;
		unsigned target;
		if(boost::source(this->m_msf[i], this->m_bipartite) >= nb_vertices_1)
		  {
		    source = boost::target(this->m_msf[i], this->m_bipartite);
		    target = boost::source(this->m_msf[i], this->m_bipartite)- nb_vertices_1;
		  }
		else
		  {
		    source = boost::source(this->m_msf[i], this->m_bipartite);
		    target = boost::target(this->m_msf[i], this->m_bipartite) - nb_vertices_1;

		  }
		*out = std::make_pair(source, target);
	      }
	}
      else
	{
	  boost::progress_display* show_progress_2 = NULL;
	  if(verbose)
	    {
	      log << "Collecting similar conformations..." << std::endl;
	      show_progress_2 = new boost::progress_display(lrmsd_map.size()*lrmsd_map[0].size()*2, log);
	    }
	  for(unsigned i = 0; i < lrmsd_map.size(); i++)
	    {
	      int min = -1;
	      for(unsigned j = 0; j < lrmsd_map[i].size(); j++)
		{
		  if(verbose)
		    ++(*show_progress_2);
		  if(lrmsd_map[i][j] < Self::s_epsilon && (min < 0 || lrmsd_map[i][j] < lrmsd_map[i][min]))
		    min = j;
		}
	      if(min >= 0)
		{
		  *out = std::make_pair(i, min);
		}
	    }
      
	  for(unsigned j = 0; j < lrmsd_map[0].size(); j++)
	    {
	      int min = -1;
	      for(unsigned i = 0; i < lrmsd_map.size(); i++)
		{
		  if(verbose)
		    ++(*show_progress_2);
		  if(lrmsd_map[i][j] < Self::s_epsilon && (min < 0 || lrmsd_map[i][j] < lrmsd_map[min][j]))
		    min = i;
		}
	      if(min >= 0)
		{
		  *out = std::make_pair(min, j);
		}
	    }
	}
      
      return out;

    }
        
  }//end namespace Modules
  
}//end namespace SBL



#endif
