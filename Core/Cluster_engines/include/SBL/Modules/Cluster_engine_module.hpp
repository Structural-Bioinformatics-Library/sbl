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

#ifndef _STL_FSTREAM_
#define _STL_FSTREAM_
#include <fstream>
#endif

#ifndef _STL_IOSTREAM_
#define _STL_IOSTREAM_
#include <iostream>
#endif

namespace SBL
{

  namespace Modules
  {

    //List of classes
    template <class ModuleTraits> class T_Cluster_engine_module;

    /**
       \sbl_add_module{Cluster_engines,T_Cluster_engine_module,
       Module which computes clusters from a cloud of points,
       Module which computes clusters from a cloud of points.
       }
    */


    template <class ModuleTraits>
    class T_Cluster_engine_module : public SBL::Modules::Module_base
    {
  
      //Types
  
    public:
  
      typedef T_Cluster_engine_module<ModuleTraits>                    Self;
  
      typedef SBL::Modules::Module_base                         Base;

      typedef typename ModuleTraits::Cluster_engine             Cluster_engine;
      
      typedef typename ModuleTraits::Point                      Point;


      //! \name Attributes
      //! @{
  
    private:

      // Inputs

      std::vector<Point>* m_points;

      // Output

      std::vector<std::size_t>    m_clusters;
      
      // Engine

      Cluster_engine  m_engine;
  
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

      inline std::vector<Point>*& get_points(void);

      inline Cluster_engine& get_engine(void);

      inline std::vector<std::size_t>& get_clusters(void);
  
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

      //! \copydoc SBL::Modules::Module_base::add_options
      inline boost::program_options::options_description add_options() override;
  
      //! \copydoc SBL::Modules::Module_base::get_name
      inline std::string get_name(void) const override;
  
      //! @}
      //! \name Optional Requirements
      //! @{
  
    public:
  
      //! \copydoc SBL::Modules::Module_base::check_options
      inline bool check_options(std::string& message) const override;
  
      //! \copydoc SBL::Modules::Module_base::report
      inline void report(const std::string& prefix) override;

      inline std::string get_output_prefix(void) const override;
  
      //! @}
  
    };//end class T_Cluster_engine_module

    //Implementation

    //! \cond INTERNAL_PUBLIC_METHODS

    template <class ModuleTraits>
    T_Cluster_engine_module<ModuleTraits>::
    T_Cluster_engine_module(void)
      : Base(),
	m_points(NULL),
	m_clusters(),
	m_engine()
    {
    }

    template <class ModuleTraits>
    T_Cluster_engine_module<ModuleTraits>::
    T_Cluster_engine_module(const Self& other)
      : Base(),
	m_points(NULL),
	m_clusters(),
	m_engine()
    {
    }

    //! \endcond

    template <class ModuleTraits>
    std::vector<typename T_Cluster_engine_module<ModuleTraits>::Point>*&
    T_Cluster_engine_module<ModuleTraits>::
    get_points(void)
    {
      return this->m_points;
    }

    template <class ModuleTraits>
    typename T_Cluster_engine_module<ModuleTraits>::Cluster_engine&
    T_Cluster_engine_module<ModuleTraits>::
    get_engine(void)
    {
      return this->m_engine;
    }

    template <class ModuleTraits>
    std::vector<std::size_t>&
    T_Cluster_engine_module<ModuleTraits>::
    get_clusters(void)
    {
      return this->m_clusters;
    }

    template <class ModuleTraits>
    void
    T_Cluster_engine_module<ModuleTraits>::
    run(unsigned verbose, std::ostream& out)
    {
      this->m_clusters.clear();
      
      if(this->m_points == NULL)
	return;

      this->m_engine(this->m_points->begin(), this->m_points->end(), std::back_inserter(this->m_clusters));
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
      std::map<std::size_t, std::size_t> cluster_sizes;
      for(unsigned i = 0; i < this->m_clusters.size(); i++)
	{
	  typename std::map<std::size_t, std::size_t>::iterator find = cluster_sizes.find(this->m_clusters[i]);
	  if(find == cluster_sizes.end())
	    cluster_sizes[this->m_clusters[i]] = 1;
	  else
	    cluster_sizes[this->m_clusters[i]]++;
	}

      out << "-- Number of clusters : " << cluster_sizes.size() << std::endl;
      out << "-- Size of clusters :";
      for(typename std::map<std::size_t, std::size_t>::const_iterator it = cluster_sizes.begin(); it != cluster_sizes.end(); it++)
	out << " (" << it->first << ", " << it->second << ")";
      out << std::endl;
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
    add_options(void)
    {
      
      boost::program_options::options_description options("Alignment Engine");
      Cluster_engine::add_options(options);
      return options;
    }

    template <class ModuleTraits>
    bool
    T_Cluster_engine_module<ModuleTraits>::
    check_options(std::string& message)const
    {
      if(!Cluster_engine::check_options(message))
	return false;
            
      return Base::check_options(message);
    }

    template <class ModuleTraits>
    std::string
    T_Cluster_engine_module<ModuleTraits>::
    get_output_prefix(void)const
    {
      return Cluster_engine::get_output_prefix();
    }


    template <class ModuleTraits>
    void
    T_Cluster_engine_module<ModuleTraits>::
    report(const std::string& prefix)
    {
      std::ofstream clusters_out((prefix + "_clusters.txt").c_str());
      this->m_engine.dump_clusters(this->m_clusters.begin(), this->m_clusters.end(), clusters_out);
      clusters_out.close();

      this->m_engine.report(this->m_points->begin(), this->m_points->end(), this->m_clusters.begin(), this->m_clusters.end(), prefix);
       
    }
    
  }//end namespace Modules
}//end namespace SBL

#endif

