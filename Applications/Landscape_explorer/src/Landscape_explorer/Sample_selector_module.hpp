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

#ifndef _SAMPLE_SELECTOR_MODULE_HPP_
#define _SAMPLE_SELECTOR_MODULE_HPP_

/**
   \file Sample_selector_module.hpp

   \brief Module for selecting a sample to extend during the explorer algorithm.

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

#ifndef _BOOST_RANDOM_HPP_
#define _BOOST_RANDOM_HPP_
#include <boost/random.hpp>
#endif

#ifndef _BOOST_GENERATOR_ITERATOR_HPP_
#define _BOOST_GENERATOR_ITERATOR_HPP_
#include <boost/generator_iterator.hpp>
#endif

#ifndef _STL_LIMITS_
#define _STL_LIMITS_
#include <limits>
#endif

#ifndef _SBL_MODELS_CONFORMATION_TRAITS_HPP_
#include <SBL/Models/Conformation_traits.hpp>
#endif


namespace SBL
{

  namespace Modules
  {
    
    //List of classes
    template <class ModuleTraits>
    class T_Sample_selector_module;
    
    /**
       \sbl_add_package_internal_class{Landscape_explorer,

       \class T_Sample_selector_module

       \brief Module for selecting a sample to extend during the explorer algorithm.

       \details Module for selecting a sample to extend during the explorer algorithm.

       \tparam ModuleTraits Traits class defining the types Exploration_parameters\, Exploration_algorithm and EL_sample_type.
       }
    */
    template <class ModuleTraits>
    class T_Sample_selector_module : public SBL::Modules::Module_base
    {

      //Types

    public:

      typedef T_Sample_selector_module<ModuleTraits>                   Self;
      
      typedef SBL::Modules::Module_base                                Base;

      typedef typename ModuleTraits::Exploration_parameters            Exploration_parameters;
      
      typedef typename ModuleTraits::Exploration_algorithm             Exploration_algorithm;
      
      typedef typename Exploration_algorithm::Sample_selector          Sample_selector;

      typedef typename Exploration_algorithm::EL_sample_rep            EL_sample_rep;
      
      typedef typename ModuleTraits::EL_sample_type                    EL_sample_type;

      typedef SBL::Models::T_Conformation_traits<EL_sample_type>         Conformation_traits;

      //Attributes
      //! \name Attributes
      //! @{
    private:


      //Input

      Exploration_parameters*    m_parameters;
      
      Exploration_algorithm* m_explorer;
      
      //Output

      EL_sample_rep                     m_selected_sample;

      //Internal

      Sample_selector*                  m_sample_selector;

    public:

      inline T_Sample_selector_module(void);

      inline T_Sample_selector_module(const Self& other);
      
      //! @}
      //! \name Accessors 
      //! @{

    public:

      inline void set_selector(Sample_selector& selector);
      
      inline Exploration_parameters*& get_exploration_parameters(void);

      inline Exploration_algorithm*& get_exploration_algorithm(void);

      inline EL_sample_rep& get_selected_sample(void);
      
      //! @}
      //! \name Mandatory Requirements
      //! @{

    public:

      //! \copydoc SBL::Modules::Module_base::run
      inline void run(unsigned verbose = 0, std::ostream& out = std::cout) override;

      //! \copydoc SBL::Modules::Module_base::statistics
      inline void statistics(std::ostream& out) override;

    //! \copydoc SBL::Modules::Module_base::get_name
      inline std::string get_name(void) const override;

      //! @}
      //! \name Optional Requirements
      //! @{

    public:

      ///! \copydoc SBL::Modules::Module_base::add_options
      inline boost::program_options::options_description add_options(void) override;

      //! \copydoc SBL::Modules::Module_base::check_options
      inline bool check_options(std::string& message) const override;

      //! \copydoc SBL::Modules::Module_base::get_output_prefix
      inline std::string get_output_prefix(void) const override;
      
      //! \copydoc SBL::Modules::Module_base::report
      inline void report(const std::string& prefix) override;
      
      //! \copydoc SBL::Modules::Module_base::is_runnable
      inline bool is_runnable(void) const override;

      //! @}

    };//end class T_Sample_selector_module

    //Immplementation

    template <class ModuleTraits>
    T_Sample_selector_module<ModuleTraits>::T_Sample_selector_module(void)
	: Base(),
	  m_parameters(NULL),
	  m_explorer(NULL),
	  m_selected_sample()
      {
      }

    template <class ModuleTraits>
    T_Sample_selector_module<ModuleTraits>::T_Sample_selector_module(const Self& other)
      : Base(other),
	m_parameters(other.m_parameters),
	m_explorer(other.m_explorer),
	m_selected_sample()
    {
    }

    template <class ModuleTraits>
    void
    T_Sample_selector_module<ModuleTraits>::
    set_selector(Sample_selector& selector)
    {
      this->m_sample_selector = &selector;
    }      

    template <class ModuleTraits>
    typename T_Sample_selector_module<ModuleTraits>::Exploration_parameters*&
    T_Sample_selector_module<ModuleTraits>::
    get_exploration_parameters(void)
    {
      return this->m_parameters;
    }
    
    template <class ModuleTraits>
    typename T_Sample_selector_module<ModuleTraits>::Exploration_algorithm*&
    T_Sample_selector_module<ModuleTraits>::
    get_exploration_algorithm(void)
    {
      return this->m_explorer;
    }

    template <class ModuleTraits>
    typename T_Sample_selector_module<ModuleTraits>::EL_sample_rep&
    T_Sample_selector_module<ModuleTraits>::
    get_selected_sample(void)
    {
      return this->m_selected_sample;
    }


    template <class ModuleTraits>
    void
    T_Sample_selector_module<ModuleTraits>::
    run(unsigned verbose, std::ostream& out)
    {
      this->m_selected_sample = (*this->m_sample_selector)(*this->m_explorer, *this->m_parameters);
      this->m_parameters->update_after_selection(*this->m_explorer, this->m_selected_sample);
    }

    template <class ModuleTraits>
    void
    T_Sample_selector_module<ModuleTraits>::
    statistics(std::ostream& out)
    {
      out << "Height of selected sample: " << Conformation_traits::get_height(*this->m_explorer->get_sample(this->m_selected_sample)) << std::endl;
    }

    template <class ModuleTraits>
    std::string
    T_Sample_selector_module<ModuleTraits>::
    get_name(void)const
    {
      return "Landscape_explorer";
    }

    template <class ModuleTraits>
    boost::program_options::options_description
    T_Sample_selector_module<ModuleTraits>::
    add_options(void)
    {
      boost::program_options::options_description options("Sample Selector");
      this->m_sample_selector->add_options(options);
      return options;
    }

    template <class ModuleTraits>
    bool
    T_Sample_selector_module<ModuleTraits>::
    check_options(std::string& message)const
    {
      bool b = this->m_sample_selector->check_options(message);
      return b;
    }

    template <class ModuleTraits>
    std::string
    T_Sample_selector_module<ModuleTraits>::
    get_output_prefix(void)const
    {
      return this->m_sample_selector->get_output_prefix();
    }
    
    template <class ModuleTraits>
    void
    T_Sample_selector_module<ModuleTraits>::
    report(const std::string& prefix)
    {
    }

    template <class ModuleTraits>
    bool
    T_Sample_selector_module<ModuleTraits>::
    is_runnable(void)const
    {
      return true;
    }

  }//end namespace Modules

}//end namespace SBL

#endif
