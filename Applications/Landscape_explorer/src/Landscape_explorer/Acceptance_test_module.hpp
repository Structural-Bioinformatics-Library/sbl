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

#ifndef _ACCEPTANCE_TEST_MODULE_HPP_
#define _ACCEPTANCE_TEST_MODULE_HPP_

/**
   \file Acceptance_test_module.hpp

   \brief Module for checking if a sample is accepted during the explorer algorithm.

   \author Frederic Cazals and Tom Dreyfus and Christine Roth

*/

#ifndef _SBL_MODULES_MODULE_BASE_HPP_
#include <SBL/Modules/Module_base.hpp>
#endif

#ifndef _SBL_CSB_METROPOLIS_PREDICATE_HPP_
#include "Metropolis_predicate.hpp"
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

//TODO : separate:

//-- parameters are removed : Problem: there are multiple updates that
//should be handled. I have to find a way to do it nicely ?

//-- insertion is removed : OK

//-- creation of class Acceptance_test without information on explorer. It requires:
// * the conformations
// * current temperature
// * possibly energy range
// * constants (Boltz ?)

//-- this module calls Acceptance_test and only do acceptance test.

//-- create UpdateParams  module and RecordNewSample module


namespace SBL
{

  namespace Modules
  {
    
    //List of classes
    template <class ModuleTraits>
    class T_Acceptance_test_module;

    /**
       \sbl_add_package_internal_class{Landscape_explorer,

       \class T_Acceptance_test_module

       \brief Module for checking if a sample is accepted duringthe explorer algorithm.

       \details Module for checking if a sample is accepted duringthe explorer algorithm.

       \tparam ModuleTraits Traits class defining the types Exploration_parameters\, Exploration_algorithm\, EL_sample_type and FT.
       }
    */
    template <class ModuleTraits>
    class T_Acceptance_test_module : public SBL::Modules::Module_base
    {

      //Types

    public:

      typedef T_Acceptance_test_module<ModuleTraits>                   Self;
      
      typedef SBL::Modules::Module_base                                Base;

      typedef typename ModuleTraits::Exploration_parameters            Exploration_parameters;
      
      typedef typename ModuleTraits::Exploration_algorithm             Exploration_algorithm;

      typedef typename ModuleTraits::FT                                FT;

      typedef typename ModuleTraits::EL_sample_type                    EL_sample_type;

      typedef typename Exploration_algorithm::EL_sample_rep            EL_sample_rep;

      typedef SBL::CSB::T_Metropolis_predicate<FT>                     Metropolis_predicate;
      
      //Attributes

    private:

      //Parameters

      //Boltzmann constant for acceptance rate in metropolis test.
      static FT                   s_Boltz_K;
      
      //Input

      Exploration_parameters*     m_parameters;
      
      Exploration_algorithm*      m_explorer;
      
      EL_sample_rep               m_selected_sample;
      
      EL_sample_type*             m_extended_sample;

      bool                        m_is_tuning_by_energy_range;
      
      //Output

      bool                        m_is_accepted;

    public:

      inline T_Acceptance_test_module(void);

      inline T_Acceptance_test_module(const Self& other);
      

      //! @}
      //! \name Accessors 
      //! @{

    public:

      inline Exploration_parameters*& get_exploration_parameters(void);

      inline Exploration_algorithm*& get_exploration_algorithm(void);

      inline EL_sample_rep& get_selected_sample(void);

      inline EL_sample_type*& get_extended_sample(void);

      inline bool& get_is_tuning_by_energy_range(void);

      inline bool& get_is_accepted(void);
      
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

      ///! \copydoc SBL::Modules::Module_base::add_options
      inline boost::program_options::options_description add_options(void)const;

      //! \copydoc SBL::Modules::Module_base::check_options
      inline bool check_options(std::string& message)const;
      
      //! \copydoc SBL::Modules::Module_base::get_output_prefix
      inline std::string get_output_prefix(void)const;
      
      //! \copydoc SBL::Modules::Module_base::report
      inline void report(const std::string& prefix);
      
      //! \copydoc SBL::Modules::Module_base::is_runnable
      inline bool is_runnable(void)const;

      //! @}

    };//end class T_Acceptance_test_module

    //Immplementation

    template <class ModuleTraits>
    typename T_Acceptance_test_module<ModuleTraits>::FT
    T_Acceptance_test_module<ModuleTraits>::s_Boltz_K = 1;

    template <class ModuleTraits>
    T_Acceptance_test_module<ModuleTraits>::T_Acceptance_test_module(void)
	: Base(),
	  m_parameters(NULL),
	  m_explorer(NULL),
	  m_selected_sample(),
	  m_extended_sample(NULL),
	  m_is_tuning_by_energy_range(false)
      {
      }

    template <class ModuleTraits>
    T_Acceptance_test_module<ModuleTraits>::T_Acceptance_test_module(const Self& other)
      : Base(other),
	m_parameters(other.m_parameters),
	m_explorer(other.m_explorer),
	m_selected_sample(other.m_selected_sample),
	m_extended_sample(other.m_extended_sample),
	m_is_tuning_by_energy_range(other.m_is_tuning_by_energy_range)
    {
    }

    template <class ModuleTraits>
    typename T_Acceptance_test_module<ModuleTraits>::Exploration_parameters*&
    T_Acceptance_test_module<ModuleTraits>::
    get_exploration_parameters(void)
    {
      return this->m_parameters;
    }
    
    template <class ModuleTraits>
    typename T_Acceptance_test_module<ModuleTraits>::Exploration_algorithm*&
    T_Acceptance_test_module<ModuleTraits>::
    get_exploration_algorithm(void)
    {
      return this->m_explorer;
    }

    template <class ModuleTraits>    typename T_Acceptance_test_module<ModuleTraits>::EL_sample_type*&
    T_Acceptance_test_module<ModuleTraits>::
    get_extended_sample(void)
    {
      return this->m_extended_sample;
    }

    template <class ModuleTraits>
    typename T_Acceptance_test_module<ModuleTraits>::EL_sample_rep&
    T_Acceptance_test_module<ModuleTraits>::
    get_selected_sample(void)
    {
      return this->m_selected_sample;
    }

    template <class ModuleTraits>
    bool&
    T_Acceptance_test_module<ModuleTraits>::
    get_is_tuning_by_energy_range(void)
    {
      return this->m_is_tuning_by_energy_range;
    }

    template <class ModuleTraits>
    bool&
    T_Acceptance_test_module<ModuleTraits>::
    get_is_accepted(void)
    {
      return this->m_is_accepted;
    }

    template <class ModuleTraits>
    void
    T_Acceptance_test_module<ModuleTraits>::
    run(unsigned verbose, std::ostream& out)
    {
      assert(this->m_extended_sample->has_height());
      assert(this->m_explorer->get_sample(this->m_selected_sample)->has_height());

      Metropolis_predicate pred(Self::s_Boltz_K, this->m_parameters->get_temperature(this->m_explorer));
      this->m_is_accepted = pred(this->m_extended_sample->get_height() -
				 this->m_explorer->get_sample(this->m_selected_sample)->get_height(), !this->m_is_tuning_by_energy_range);
    }

    template <class ModuleTraits>
    void
    T_Acceptance_test_module<ModuleTraits>::
    statistics(std::ostream& out)
    {
      if(this->m_is_accepted)
	out << "Accepted sample at temperature " << this->m_parameters->get_temperature(this->m_explorer) << std::endl;
      else
	out << "Rejected sample at temperature " << this->m_parameters->get_temperature(this->m_explorer) << std::endl;
    }

    template <class ModuleTraits>
    T_Acceptance_test_module<ModuleTraits>*
    T_Acceptance_test_module<ModuleTraits>::
    clone(void)const
    {
      return new Self(*this);
    }

    template <class ModuleTraits>
    std::string
    T_Acceptance_test_module<ModuleTraits>::
    get_name(void)const
    {
      return "Landscape_explorer";
    }

    template <class ModuleTraits>
    boost::program_options::options_description
    T_Acceptance_test_module<ModuleTraits>::
    add_options(void)const
    {
      boost::program_options::options_description options("Acceptance Test");

      options.add_options()
	("Boltzmann-constant", boost::program_options::value<FT>(&Self::s_Boltz_K)->default_value(1), "Boltzmann constant for computing Metropolis criterion (default is 1, i.e ignored).");

      return options;
    }

    template <class ModuleTraits>
    bool
    T_Acceptance_test_module<ModuleTraits>::
    check_options(std::string& message)const
    {
      std::ostringstream oss;
      if(Self::s_Boltz_K <= 0)
	{
	  oss << "Error: Boltzmann constant should be strictely positive but is set to " << Self::s_Boltz_K << " !";
	  message = oss.str();
	  return false;
	}
      return true;
    }

    template <class ModuleTraits>
    std::string
    T_Acceptance_test_module<ModuleTraits>::
    get_output_prefix(void)const
    {
      std::ostringstream oss;
      if(Self::s_Boltz_K != 1)
	oss << "_BoltzK_" << Self::s_Boltz_K << "_";
      std::string prefix = oss.str();
      while(prefix.find_first_of('.') != std::string::npos)
       	prefix.replace(prefix.find_first_of('.'), 1, "_dot_");
      return prefix;
    }

    template <class ModuleTraits>
    void
    T_Acceptance_test_module<ModuleTraits>::
    report(const std::string& prefix)
    {
    }

    template <class ModuleTraits>
    bool
    T_Acceptance_test_module<ModuleTraits>::
    is_runnable(void)const
    {
      return true;
    }
  
  }//end namespace Modules

}//end namespace SBL

#endif
