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
//                 Simon Marillet <simon.marillet@inria.fr>
//                
//                
#ifndef _SBL_MODULES_CLUSTER_ENGINE_MODULE_HPP_
#define _SBL_MODULES_CLUSTER_ENGINE_MODULE_HPP_

/**
   \file Cluster_engine_module.hpp

   \brief Module for clustering using K-means.

   \author Frederic Cazals, Tom Dreyfus

   \details 

   <b>Namespace</b>: Modules\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :

 */

#ifndef _SBL_MODULES_MODULE_BASE_HPP_
#include <SBL/Modules/Module_base.hpp>
#endif

#ifndef _SBL_GT_CLUSTER_ENGINE_K_MEANS_HPP_
#include <SBL/GT/Cluster_engine_k_means.hpp>
#endif

namespace SBL
{

  namespace Modules
  {

    //List of classes
    template <class ModuleTraits> class T_Cluster_engine_module;

    /**
       \sbl_add_module{Cluster_engines, T_Cluster_engine_module,
       Module which computes k clusters from a cloud of points,
     
       }
    */


    template <class ModuleTraits>
    class T_Cluster_engine_module : public SBL::Modules::Module_base
    {
  
      //Types
  
    public:
  
      typedef T_Cluster_engine_module<ModuleTraits>                    Self;
  
      typedef SBL::Modules::Module_base                         Base;

      typedef typename ModuleTraits::Geometric_kernel           Geometric_kernel;

      typedef typename ModuleTraits::Distance                   Distance;

      typedef SBL::GT::T_Cluster_engine_k_means_point_selector_random
      <Geometric_kernel>                                        Selector_random;

      typedef SBL::GT::T_Cluster_engine_k_means_point_selector_plus_plus
      <Geometric_kernel, Distance>                              Selector_plus_plus;

      typedef SBL::GT::T_Cluster_engine_k_means_point_selector_minimax
      <Geometric_kernel, Distance>                              Selector_minimax;

      typedef SBL::GT::T_Cluster_engine_k_means<Geometric_kernel, Distance>    K_means;

      typedef typename K_means::Center_of_mass                  Center_of_mass;
      
      typedef typename Geometric_kernel::Point_d                Point_d;
      
      
      typedef typename Geometric_kernel::FT                     FT;
      
      //! @}
      //! \name Attributes
      //! @{
  
    private:

      // Inputs

      std::vector<Point_d>* m_points;

      // Output

      FT                          m_score;

      std::vector<std::size_t>    m_clusters;

      std::vector<Center_of_mass> m_centers;

      // Engine

      K_means  m_engine;

      //Parameters
  
      //! Maximal number of iterations
      static unsigned s_iter_max;
  
      //! Number of clusters
      static unsigned s_k;
  
      //! If non-negative, seed for random generators
      static int s_seed;
  
      //! Type of selector
      static std::string s_selector_mode;
  
      //! \cond INTERNAL_PUBLIC_METHODS
  
      //! @}
      //! \name Constructors / Destructors
      //! @{
  
    public:
  
      //! Constructs the module with default parameters, and no input / output..
      inline T_Cluster_engine_module(void);
  
      //! Constructs the module by cloning the parameters but not the input / output.
      inline T_Cluster_engine_module(const Self& other);
  
      //! \endcond
  
      //! @}
      //! \name Input Accessors and modifiers
      //! @{

    public:

      inline std::vector<Point_d>*& get_points(void);

      inline const FT& get_score(void);

      inline std::vector<std::size_t>& get_clusters(void);

      inline std::vector<Center_of_mass>& get_centers(void);

      static inline void set_k(unsigned k);	
  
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

      //! \copydoc SBL::Modules::Module_base::add_options
      inline boost::program_options::options_description add_options() const;
  
      //! \copydoc SBL::Modules::Module_base::get_name
      inline std::string get_name(void)const;
  
      //! @}
      //! \name Optional Requirements
      //! @{
  
    public:
  
      //! \copydoc SBL::Modules::Module_base::check_options
      inline bool check_options(std::string& message)const;
  
      //! \copydoc SBL::Modules::Module_base::report
      inline void report(const std::string& prefix);
  
      //! @}
  
    };//end class T_Cluster_engine_module

    //Implementation

    template <class ModuleTraits>
    unsigned T_Cluster_engine_module<ModuleTraits>::s_iter_max = 10;

    template <class ModuleTraits>
    unsigned T_Cluster_engine_module<ModuleTraits>::s_k = 0;

    template <class ModuleTraits>
    int T_Cluster_engine_module<ModuleTraits>::s_seed = -1;

    template <class ModuleTraits>
    std::string T_Cluster_engine_module<ModuleTraits>::s_selector_mode = "random";

    //! \cond INTERNAL_PUBLIC_METHODS

    template <class ModuleTraits>
    T_Cluster_engine_module<ModuleTraits>::
    T_Cluster_engine_module(void)
      : Base(),
	m_points(NULL),
	m_score(0),
	m_clusters(),
	m_centers(),
	m_engine()
    {
    }

    template <class ModuleTraits>
    T_Cluster_engine_module<ModuleTraits>::
    T_Cluster_engine_module(const Self& other)
      : Base(),
	m_points(NULL),
	m_score(0),
	m_clusters(),
	m_centers(),
	m_engine()
    {
    }

    //! \endcond

    template <class ModuleTraits>
    std::vector<typename T_Cluster_engine_module<ModuleTraits>::Point_d>*&
    T_Cluster_engine_module<ModuleTraits>::
    get_points(void)
    {
      return this->m_points;
    }

    template <class ModuleTraits>
    const typename T_Cluster_engine_module<ModuleTraits>::FT&
    T_Cluster_engine_module<ModuleTraits>::
    get_score(void)
    {
      return this->m_score;
    }

    template <class ModuleTraits>
    std::vector<std::size_t>&
    T_Cluster_engine_module<ModuleTraits>::
    get_clusters(void)
    {
      return this->m_clusters;
    }

    template <class ModuleTraits>
    std::vector<typename T_Cluster_engine_module<ModuleTraits>::Center_of_mass>&
    T_Cluster_engine_module<ModuleTraits>::
    get_centers(void)
    {
      return this->m_centers;
    }

    template <class ModuleTraits>
    void
    T_Cluster_engine_module<ModuleTraits>::
    set_k(unsigned k)
    {
      Self::s_k = k;
    }

    template <class ModuleTraits>
    void
    T_Cluster_engine_module<ModuleTraits>::
    run(unsigned verbose, std::ostream& out)
    {
      this->m_engine.set_maximal_number_of_iterations(Self::s_iter_max);
      this->m_clusters.clear();
      this->m_centers.clear();
      if(this->m_points == NULL)
	return;
      
      if(Self::s_selector_mode.compare("random") == 0)
	{
	  if(Self::s_seed >= 0)
	    {
	      Selector_random selector(Self::s_seed);
	      this->m_score = this->m_engine(Self::s_k, selector, this->m_points->begin(), this->m_points->end(), std::back_inserter(this->m_clusters));
	    }
	  else
	    {
	      Selector_random selector;
	      this->m_score = this->m_engine(Self::s_k, selector, this->m_points->begin(), this->m_points->end(), std::back_inserter(this->m_clusters));
	    }
	}
      else if(Self::s_selector_mode.compare("plusplus") == 0)
	{
	  if(Self::s_seed >= 0)
	    {
	      Selector_plus_plus selector(Self::s_seed);
	      this->m_score = this->m_engine(Self::s_k, selector, this->m_points->begin(), this->m_points->end(), std::back_inserter(this->m_clusters));
	    }
	  else
	    {
	      Selector_plus_plus selector;
	      this->m_score = this->m_engine(Self::s_k, selector, this->m_points->begin(), this->m_points->end(), std::back_inserter(this->m_clusters));
	    }	  
	}
      else if(Self::s_selector_mode.compare("minimax") == 0)
	{
	  if(Self::s_seed >= 0)
	    {
	      Selector_minimax selector(Self::s_seed);
	      this->m_score = this->m_engine(Self::s_k, selector, this->m_points->begin(), this->m_points->end(), std::back_inserter(this->m_clusters));
	    }
	  else
	    {
	      Selector_minimax selector;
	      this->m_score = this->m_engine(Self::s_k, selector, this->m_points->begin(), this->m_points->end(), std::back_inserter(this->m_clusters));
	    }	  
	}

      this->m_engine.get_centers_of_mass(this->m_points->begin(), this->m_points->end(), this->m_clusters.begin(), this->m_clusters.end(), std::back_inserter(this->m_centers));
    }

    template <class ModuleTraits>
    bool
    T_Cluster_engine_module<ModuleTraits>::
    is_runnable(void)const
    {
      return this->m_points != NULL;
    }

    template <class ModuleTraits>
    void
    T_Cluster_engine_module<ModuleTraits>::
    statistics(std::ostream& out)
    {
      out << "Score : " << this->m_score << std::endl;
    }

    template <class ModuleTraits>
    std::string
    T_Cluster_engine_module<ModuleTraits>::
    get_name(void)const
    {
      return "SBL::Modules::T_Cluster_engine_module";
    }

    template <class ModuleTraits>
    boost::program_options::options_description
    T_Cluster_engine_module<ModuleTraits>::
    add_options(void)const
    {
      boost::program_options::options_description options("Alignment Engine");
      options.add_options()
	("k-means-k", 
	 boost::program_options::value<unsigned>(&Self::s_k), 
	 "Number of clusters (at least 1)")
	("k-means-rseed", 
	 boost::program_options::value<int>(&Self::s_seed), 
	 "Seed for random engines (default is time)")
	("k-means-selector", 
	 boost::program_options::value<std::string>(&Self::s_selector_mode)->default_value("random"), 
	 "Selector for initializing the first centers : random (default), plusplus or minimax")
	("k-means-itermax", 
	 boost::program_options::value<unsigned>(&Self::s_iter_max)->default_value(10), 
	 "Maximal number of iterations of k-means before stopping");

      return options;
    }

    template <class ModuleTraits>
    bool
    T_Cluster_engine_module<ModuleTraits>::
    check_options(std::string& message)const
    {
      std::ostringstream oss;
      if(Self::s_k < 1)
	{
	  oss << "Error : k should be strictely positive but is " << Self::s_k;
	  message = oss.str();
	  return false;
	}
      if(Self::s_iter_max < 1)
	{
	  oss << "Error : maximal number of iterations should be strictely positive but is " << Self::s_iter_max;
	  message = oss.str();
	  return false;
	}
      if(Self::s_selector_mode.compare("random") != 0 &&
	 Self::s_selector_mode.compare("plusplus") != 0 &&
	 Self::s_selector_mode.compare("minimax") != 0)
	{
	  oss << "Error : selectore mode should be random|plusplus|minimax but is " << Self::s_selector_mode;
	  message = oss.str();
	  return false;
	}
      
      return Base::check_options(message);
    }


    template <class ModuleTraits>
    void
    T_Cluster_engine_module<ModuleTraits>::
    report(const std::string& prefix)
    {
      std::ofstream clusters_out((prefix + "_clusters.txt").c_str());
      this->m_engine.dump_clusters(this->m_clusters.begin(), this->m_clusters.end(), clusters_out);
      clusters_out.close();
      
      std::ofstream centers_out((prefix + "_centers_of_mass.txt").c_str());
      this->m_engine.dump_centers(this->m_centers.begin(), this->m_centers.end(), centers_out);
      centers_out.close();
 
    }
    
  }//end namespace Modules
}//end namespace SBL

#endif

