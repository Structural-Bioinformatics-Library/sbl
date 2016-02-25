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
// Author(s)     : Christine Roth
//                 Frédéric Cazals
//                 Tom Dreyfus
//                 
// Contact       : sbl-contact@inria.fr
//

#ifndef _RECORD_NEW_SAMPLE_MODULE_HPP_
#define _RECORD_NEW_SAMPLE_MODULE_HPP_

/**
   \file Record_new_sample_module.hpp

   \brief Module for checking if a sample is accepted during the explorer algorithm.

   \author Frederic Cazals and Tom Dreyfus and Christine Roth

*/

#ifndef _SBL_MODULES_MODULE_BASE_HPP_
#include <SBL/Modules/Module_base.hpp>
#endif

#ifndef _BOOST_FORMAT_HPP_
#define _BOOST_FORMAT_HPP_
#include <boost/format.hpp>
#endif

#ifndef _BOOST_SERIALIZATION_NVP_HPP_
#define _BOOST_SERIALIZATION_NVP_HPP_
#include <boost/serialization/nvp.hpp>
#endif

#ifndef _STL_LIMITS_
#define _STL_LIMITS_
#include <limits>
#endif

namespace SBL
{

  namespace Modules
  {
    
    //List of classes
    template <class ModuleTraits>
    class T_Record_new_sample_module;

    /**
       \sbl_add_package_internal_class{Landscape_explorer,

       \class T_Record_new_sample_module

       \brief Module for recording a new sample in the exploration engine.

       \details Module for recording a new sample in the exploration engine.

       \tparam ModuleTraits Traits class defining the types Exploration_parameters\, Exploration_algorithm\, EL_sample_type and FT.
       }
    */
    template <class ModuleTraits>
    class T_Record_new_sample_module : public SBL::Modules::Module_base
    {

      //Types

    public:

      typedef T_Record_new_sample_module<ModuleTraits>                 Self;
      
      typedef SBL::Modules::Module_base                                Base;

      typedef typename ModuleTraits::Exploration_parameters            Exploration_parameters;
      
      typedef typename ModuleTraits::Exploration_algorithm             Exploration_algorithm;

      typedef typename ModuleTraits::FT                                FT;

      typedef typename ModuleTraits::EL_sample_type                    EL_sample_type;

      typedef typename Exploration_algorithm::EL_sample_rep            EL_sample_rep;

      //Attributes

    private:

      //Parameters
      
      //Input

      Exploration_parameters*     m_parameters;
      
      Exploration_algorithm*      m_explorer;
      
      EL_sample_rep               m_selected_sample;
      
      EL_sample_type*             m_extended_sample;

    public:

      inline T_Record_new_sample_module(void);

      inline T_Record_new_sample_module(const Self& other);
      

      //! @}
      //! \name Accessors 
      //! @{

    public:

      inline Exploration_parameters*& get_exploration_parameters(void);

      inline Exploration_algorithm*& get_exploration_algorithm(void);

      inline EL_sample_rep& get_selected_sample(void);

      inline EL_sample_type*& get_extended_sample(void);
      
      //! @}
      //! \name Mandatory Requirements
      //! @{

    public:

      //! \copydoc SBL::Modules::Module_base::run
      inline void run(unsigned verbose = 0, std::ostream& out = std::cout);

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
      
      //! \copydoc SBL::Modules::Module_base::report
      inline void report(const std::string& prefix);
      
      //! \copydoc SBL::Modules::Module_base::is_runnable
      inline bool is_runnable(void)const;

      //! @}

    };//end class T_Record_new_sample_module

    //Immplementation

    template <class ModuleTraits>
    T_Record_new_sample_module<ModuleTraits>::T_Record_new_sample_module(void)
	: Base(),
	  m_parameters(NULL),
	  m_explorer(NULL),
	  m_selected_sample(),
	  m_extended_sample(NULL)
      {
      }

    template <class ModuleTraits>
    T_Record_new_sample_module<ModuleTraits>::T_Record_new_sample_module(const Self& other)
      : Base(other),
	m_parameters(other.m_parameters),
	m_explorer(other.m_explorer),
	m_selected_sample(other.m_selected_sample),
	m_extended_sample(other.m_extended_sample)
    {
    }

    template <class ModuleTraits>
    typename T_Record_new_sample_module<ModuleTraits>::Exploration_parameters*&
    T_Record_new_sample_module<ModuleTraits>::
    get_exploration_parameters(void)
    {
      return this->m_parameters;
    }
    
    template <class ModuleTraits>
    typename T_Record_new_sample_module<ModuleTraits>::Exploration_algorithm*&
    T_Record_new_sample_module<ModuleTraits>::
    get_exploration_algorithm(void)
    {
      return this->m_explorer;
    }

    template <class ModuleTraits>
    typename T_Record_new_sample_module<ModuleTraits>::EL_sample_type*&
    T_Record_new_sample_module<ModuleTraits>::
    get_extended_sample(void)
    {
      return this->m_extended_sample;
    }

    template <class ModuleTraits>
    typename T_Record_new_sample_module<ModuleTraits>::EL_sample_rep&
    T_Record_new_sample_module<ModuleTraits>::
    get_selected_sample(void)
    {
      return this->m_selected_sample;
    }

    template <class ModuleTraits>
    void
    T_Record_new_sample_module<ModuleTraits>::
    run(unsigned verbose, std::ostream& out)
    {
      assert(this->m_extended_sample->has_height());

      this->m_explorer->insert(*this->m_parameters, this->m_extended_sample);
    }

    template <class ModuleTraits>
    void
    T_Record_new_sample_module<ModuleTraits>::
    statistics(std::ostream& out)
    {
    }

    template <class ModuleTraits>
    T_Record_new_sample_module<ModuleTraits>*
    T_Record_new_sample_module<ModuleTraits>::
    clone(void)const
    {
      return new Self(*this);
    }

    template <class ModuleTraits>
    std::string
    T_Record_new_sample_module<ModuleTraits>::
    get_name(void)const
    {
      return "Landscape_explorer";
    }

    template <class ModuleTraits>
    void
    T_Record_new_sample_module<ModuleTraits>::
    report(const std::string& prefix)
    {
    }

    template <class ModuleTraits>
    bool
    T_Record_new_sample_module<ModuleTraits>::
    is_runnable(void)const
    {
      return true;
    }
  
  }//end namespace Modules

}//end namespace SBL

#endif
