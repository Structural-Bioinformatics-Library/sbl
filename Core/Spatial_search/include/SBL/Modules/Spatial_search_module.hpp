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
#ifndef _SBL_MODULES_SPATIAL_SEARCH_MODULE_HPP_
#define _SBL_MODULES_SPATIAL_SEARCH_MODULE_HPP_

/**
   \file Spatial_search_module.hpp

   \brief Module building a data base for spatial-search from an input set of points.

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

#ifndef _SBL_GT_NN_METRIC_TREE_HPP_
#include <SBL/GT/NN_metric_tree.hpp>
#endif

#ifndef _SBL_GT_ANN_METRIC_SPACE_PROXIMITY_TREE_HPP_
#include <SBL/GT/ANN_metric_space_proximity_tree.hpp>
#endif


#ifndef _SBL_GT_ANN_META_HPP_
#include <SBL/GT/ANN_meta.hpp>
#endif

#ifndef _SBL_MODULES_MODULE_BASE_HPP_
#include <SBL/Modules/Module_base.hpp>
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
    template <class ModuleTraits, class ApproximatedSpatialSearchEngine> class T_Spatial_search_module;

    /**
       \sbl_add_module{Spatial_search,T_Spatial_search_module,
       Module building a data base for spatial-search from an input set of points.,
       Module building a data base for spatial-search from an input set of points
       \details It is designed such that a user has the choice between
       an exact and an approximated spatial search engine.      

       \tparam ModuleTraits Traits class defining the types T_Spatial_search_module::Points_Container\, T_Spatial_search_module::Distance\, T_Spatial_search_module::Approximated_spatial_search_engine.
       }
    */
    template <class ModuleTraits,
	      class ApproximatedSpatialSearchEngine = SBL::GT::T_ANN_meta<SBL::GT::T_ANN_metric_space_proximity_tree<typename ModuleTraits::Distance> > >
    class T_Spatial_search_module : public SBL::Modules::Module_base
    {

      //Types

    public:

      typedef T_Spatial_search_module<ModuleTraits, ApproximatedSpatialSearchEngine> Self;

      typedef SBL::Modules::Module_base             Base;

      //! \name Traits Requirements
      //! @{

    public:

      //! \brief Container of points to insert
      typedef typename ModuleTraits::Points_container                    Points_container;

      //! \brief Definition of a point
      typedef typename Points_container::value_type                      Point;

      //! \brief Distance between two input points
      typedef typename ModuleTraits::Distance                            Distance;

      // //! \copydoc SBL::GT::T_NN_linear_scan
      // typedef SBL::GT::T_NN_linear_scan<Distance>                            Exact_spatial_search_engine;
      //! \copydoc SBL::GT::T_NN_metric_tree
      typedef SBL::GT::T_NN_metric_tree<Distance>                            Exact_spatial_search_engine;

      //! Distance number type that is returned.
      typedef typename Distance::FT                                      FT;


      //! \brief Approximated spatial search engine (e.g SBL::GT::T_ANN_meta)
      typedef ApproximatedSpatialSearchEngine                            Approximated_spatial_search_engine;

      class Spatial_search_engine;

      //! @}
      //! \name Attributes
      //! @{

    private:

      //! Input container of points.
      Points_container*                            m_points;

      Spatial_search_engine                        m_nn;

      //! Tag to check if approximated or exact search is used.
      static bool                                  s_use_exact;

      //! \cond INTERNAL_PUBLIC_METHODS

      //! @}
      //! \name Constructors / Destructors
      //! @{
    
    public:
  
      //! Constructs the module with default parameters, and no input / output..
      inline T_Spatial_search_module(void);
  
      //! Constructs the module by cloning the parameters but not the input / output.
      inline T_Spatial_search_module(const Self& other);

      //! Destructs the \sbl_eql{\alpha}-complex.
      inline ~T_Spatial_search_module(void);

      //! \endcond

      //! @}
      //! \name Input Accessors
      //! @{
    
    public:

      //! Reference to the input pointa container.
      inline Points_container*& get_points(void);

      //! @}
      //! \name Output Accessors
      //! @{
    
    public:

      //! Reference to the spatial search engine.
      inline Spatial_search_engine& get_spatial_search_engine(void);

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

      //! \copydoc SBL::Modules::Module_base::get_name
      inline std::string get_name(void)const;

      //! @}
      //! \name Optional Requirements
      //! @{
    
    public:

      inline boost::program_options::options_description add_options(void)const;

      //! \copydoc SBL::Modules::Module_base::check_options
      inline bool check_options(std::string& message)const;

      //! \copydoc SBL::Modules::Module_base::get_output_prefix
      inline std::string get_output_prefix(void)const;

      //! \copydoc SBL::Modules::Module_base::report
      inline void report(const std::string& prefix);

      //! @}

    };//end class T_Spatial_search_module
  
    //Implementation


    template <class ModuleTraits, class ApproximatedSpatialSearchEngine>
    class T_Spatial_search_module<ModuleTraits, ApproximatedSpatialSearchEngine>::Spatial_search_engine
    {

    private:

      Exact_spatial_search_engine*        m_enn;

      Approximated_spatial_search_engine* m_ann;

      bool                                m_use_exact;

    public:

      inline Spatial_search_engine(void)
	: m_enn(NULL),
	  m_ann(NULL),
	  m_use_exact(false)
      {
      }

      inline Spatial_search_engine(const Spatial_search_engine& other)
	: m_enn(other.m_enn),
	  m_ann(other.m_ann),
	  m_use_exact(other.m_use_exact)
      {
      }

      inline ~Spatial_search_engine(void)
      {
	this->clear();
      }

      inline void clear(void)
      {
	if(this->m_enn != NULL)
	  delete this->m_enn;
	this->m_enn = NULL;
	if(this->m_ann != NULL)
	  delete this->m_ann;
	this->m_ann = NULL;
      }

      inline Exact_spatial_search_engine* get_exact(void)
      {
	return this->m_enn;
      }

      inline Approximated_spatial_search_engine* get_approximated(void)
      {
	return this->m_ann;
      }

      inline void set_exact_mode(bool b)
      {
	this->m_use_exact = b;
      }

      inline FT get_distance(const Point& p, const Point& q)const
      {
	if(this->m_use_exact)
	  return this->m_enn->get_distance(p, q);
	else
	  return this->m_ann->get_distance(p, q);
      }

      inline const Point& get_point(unsigned int i)const
      {
	if(this->m_use_exact)
	  return this->m_enn->get_point(i);
	else
	  return this->m_ann->get_point(i);
      }

      inline unsigned get_number_of_points(void)const
      {
	if(this->m_use_exact)
	  return this->m_enn->get_number_of_points();
	else
	  return this->m_ann->get_number_of_points();
      }

      inline void insert(const Point& p)
      {
	if(this->m_use_exact)
	  {
	    if(this->m_enn == NULL)
	      this->m_enn = new Exact_spatial_search_engine();
	    this->m_enn->insert(p);
	  }
	else
	  {
	    if(this->m_ann == NULL)
	      this->m_ann = new Approximated_spatial_search_engine();
	    this->m_ann->insert(p);
	  }
      }

      template <class InputIterator>
      inline void insert(InputIterator begin, InputIterator end)
      {
	if(this->m_use_exact)
	  {
	    if(this->m_enn == NULL)
	      this->m_enn = new Exact_spatial_search_engine();
	    this->m_enn->insert(begin, end);
	  }
	else
	  {
	    if(this->m_ann == NULL)
	      this->m_ann = new Approximated_spatial_search_engine();
	    this->m_ann->insert(begin, end);
	  }
      }

      inline int get_nearest_neighbor(const Point& p, bool self_allowed)const
      {
	if(this->m_use_exact)
	  return this->m_enn->get_nearest_neighbor(p, self_allowed);
	else
	  return this->m_ann->get_nearest_neighbor(p, self_allowed);
      }      

    };
    

    template <class ModuleTraits, class ApproximatedSpatialSearchEngine>
    bool
    T_Spatial_search_module<ModuleTraits, ApproximatedSpatialSearchEngine>::s_use_exact = false;


    //! \cond INTERNAL_PUBLIC_METHODS
    
    template <class ModuleTraits, class ApproximatedSpatialSearchEngine>
    T_Spatial_search_module<ModuleTraits, ApproximatedSpatialSearchEngine>::
    T_Spatial_search_module(void)
      : Base(),
	m_points(NULL)
    {
    }

    template <class ModuleTraits, class ApproximatedSpatialSearchEngine>
    T_Spatial_search_module<ModuleTraits, ApproximatedSpatialSearchEngine>::
    T_Spatial_search_module(const Self& other)
      : Base(),
	m_points(other.m_points),
	m_nn(other.m_nn)
    {
    }
  
    template <class ModuleTraits, class ApproximatedSpatialSearchEngine>
    T_Spatial_search_module<ModuleTraits, ApproximatedSpatialSearchEngine>::
    ~T_Spatial_search_module(void)
    {
    }

    //! \endcond

    template <class ModuleTraits, class ApproximatedSpatialSearchEngine>
    typename T_Spatial_search_module<ModuleTraits, ApproximatedSpatialSearchEngine>::Points_container*&
    T_Spatial_search_module<ModuleTraits, ApproximatedSpatialSearchEngine>::
    get_points(void)
    {
      return this->m_points;
    }

    template <class ModuleTraits, class ApproximatedSpatialSearchEngine>
    typename T_Spatial_search_module<ModuleTraits, ApproximatedSpatialSearchEngine>::Spatial_search_engine&
    T_Spatial_search_module<ModuleTraits, ApproximatedSpatialSearchEngine>::
    get_spatial_search_engine(void)
    {
      return this->m_nn;
    }

    template <class ModuleTraits, class ApproximatedSpatialSearchEngine>
    void
    T_Spatial_search_module<ModuleTraits, ApproximatedSpatialSearchEngine>::
    run(unsigned verbose, std::ostream& out)
    {
      this->m_nn.set_exact_mode(Self::s_use_exact);
#ifndef SBL_OPENMP
      if(verbose)
	{
	  out << "Creating database of size " << this->m_points->size() << " ..." << std::endl;
	  boost::progress_display show_progress(this->m_points->size(), out);
	  for(typename Points_container::iterator it = this->m_points->begin(); it != this->m_points->end(); it++)
	    {
	      ++show_progress;
	      this->m_nn.insert(*it);
	    }
	}
      else
#endif
	{
	  this->m_nn.insert(this->m_points->begin(), this->m_points->end());
	}
    }

    template <class ModuleTraits, class ApproximatedSpatialSearchEngine>
    bool
    T_Spatial_search_module<ModuleTraits, ApproximatedSpatialSearchEngine>::
    is_runnable(void)const
    {
      return true;
    }

    template <class ModuleTraits, class ApproximatedSpatialSearchEngine>
    void
    T_Spatial_search_module<ModuleTraits, ApproximatedSpatialSearchEngine>::
    statistics(std::ostream& out)
    {
    }

    template <class ModuleTraits, class ApproximatedSpatialSearchEngine>
    std::string
    T_Spatial_search_module<ModuleTraits, ApproximatedSpatialSearchEngine>::
    get_name(void)const
    {
      return "Spatial_search";
    }

    template <class ModuleTraits, class ApproximatedSpatialSearchEngine>
    boost::program_options::options_description
    T_Spatial_search_module<ModuleTraits, ApproximatedSpatialSearchEngine>::
    add_options(void)const
    {
      boost::program_options::options_description options("Spatial Search");
      options.add_options()
	("exact-search",
	 boost::program_options::bool_switch(&Self::s_use_exact)->default_value(false)->implicit_value(true), "Use an exact search rather than approximated.");
      return options;
    }

    template <class ModuleTraits, class ApproximatedSpatialSearchEngine>
    bool
    T_Spatial_search_module<ModuleTraits, ApproximatedSpatialSearchEngine>::
    check_options(std::string& message)const
    {
      return Base::check_options(message);
    }

    template <class ModuleTraits, class ApproximatedSpatialSearchEngine>
    std::string
    T_Spatial_search_module<ModuleTraits, ApproximatedSpatialSearchEngine>::
    get_output_prefix(void)const
    {
      if(Self::s_use_exact)
	return "_use_exact_search_";
      else
	return "";
    }

    template <class ModuleTraits, class ApproximatedSpatialSearchEngine>
    void
    T_Spatial_search_module<ModuleTraits, ApproximatedSpatialSearchEngine>::
    report(const std::string& prefix)
    {
    }

  }//end namespace Modules

}//end namespace SBL

#endif
