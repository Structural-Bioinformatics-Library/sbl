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

#ifndef _SAMPLE_EXTENDER_MODULE_HPP_
#define _SAMPLE_EXTENDER_MODULE_HPP_

#include <SBL/Modules/Module_base.hpp>

#include <boost/format.hpp>

#include <boost/serialization/nvp.hpp>

#include <SBL/Models/Sample_manipulators.hpp>

#include <boost/random.hpp>

#include <boost/generator_iterator.hpp>

#include <limits>


namespace SBL
{

  namespace Modules
  {
    
    //List of classes
    template <class ModuleTraits>
    class T_Sample_extender_module;

    /**
       \sbl_add_package_main_class{Landscape_explorer, T_Sample_extender_module,
       Module generating a sample by extension to a given one
       Requirements are...

       }
    */
    template <class ModuleTraits>
    class T_Sample_extender_module : public SBL::Modules::Module_base
    {

      //Types

    public:

      typedef T_Sample_extender_module<ModuleTraits>                   Self;
      
      typedef SBL::Modules::Module_base                                Base;

      typedef typename ModuleTraits::Landscape_explorer_parameters     Landscape_explorer_parameters;
      
      typedef typename ModuleTraits::Sampled_landscape_data_structure  Sampled_landscape_data_structure;
      
      typedef typename ModuleTraits::Sample_extender                   Sample_extender;

      typedef typename Sampled_landscape_data_structure::EL_sample_rep EL_sample_rep;
      
      typedef typename ModuleTraits::EL_sample_type                    EL_sample_type;

      //Attributes

    private:


      //Input

      Landscape_explorer_parameters*    m_parameters;
      
      Sampled_landscape_data_structure* m_landscape;
      
      EL_sample_rep                     m_selected_sample;

      //Output

      EL_sample_type*                   m_extended_sample;

      //Internal

      Sample_extender                   m_extender;

    public:

      inline T_Sample_extender_module(void);

      inline T_Sample_extender_module(const Self& other);
      

      //! @}
      //! \name Accessors 
      //! @{

    public:

      inline Landscape_explorer_parameters*& get_landscape_explorer_parameters(void);

      inline Sampled_landscape_data_structure*& get_sampled_landscape(void);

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

      ///! \copydoc SBL::Module_base::add_options                                                                                              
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

    };//end class T_Sample_extender_module

    //Immplementation

    template <class ModuleTraits>
    T_Sample_extender_module<ModuleTraits>::T_Sample_extender_module(void)
	: Base(),
	  m_parameters(NULL),
	  m_landscape(NULL),
	  m_selected_sample(),
	  m_extended_sample()
      {
      }

    template <class ModuleTraits>
    T_Sample_extender_module<ModuleTraits>::T_Sample_extender_module(const Self& other)
      : Base(other),
	m_parameters(other.m_parameters),
	m_landscape(other.m_landscape),
	m_selected_sample(other.m_selected_sample),
	m_extended_sample(NULL)
    {
    }

    template <class ModuleTraits>
    typename T_Sample_extender_module<ModuleTraits>::Landscape_explorer_parameters*&
    T_Sample_extender_module<ModuleTraits>::
    get_landscape_explorer_parameters(void)
    {
      return this->m_parameters;
    }
    
    template <class ModuleTraits>
    typename T_Sample_extender_module<ModuleTraits>::Sampled_landscape_data_structure*&
    T_Sample_extender_module<ModuleTraits>::
    get_sampled_landscape(void)
    {
      return this->m_landscape;
    }

    template <class ModuleTraits>
    typename T_Sample_extender_module<ModuleTraits>::EL_sample_rep&
    T_Sample_extender_module<ModuleTraits>::
    get_selected_sample(void)
    {
      return this->m_selected_sample;
    }

    template <class ModuleTraits>
    typename T_Sample_extender_module<ModuleTraits>::EL_sample_type*&
    T_Sample_extender_module<ModuleTraits>::
    get_extended_sample(void)
    {
      return this->m_extended_sample;
    }

    template <class ModuleTraits>
    void
    T_Sample_extender_module<ModuleTraits>::
    run(unsigned verbose, std::ostream& out)
    {
      this->m_extended_sample = this->m_extender(*this->m_landscape, *this->m_parameters, this->m_selected_sample);
    }
    
    template <class ModuleTraits>
    void
    T_Sample_extender_module<ModuleTraits>::
    statistics(std::ostream& out)
    {
      out << "Height of extended sample: " << this->m_extended_sample->get_height() << std::endl;
      this->m_extender.statistics(*this->m_landscape, *this->m_parameters, out);
    }

    template <class ModuleTraits>
    T_Sample_extender_module<ModuleTraits>*
    T_Sample_extender_module<ModuleTraits>::
    clone(void)const
    {
      return new Self(*this);
    }

    template <class ModuleTraits>
    std::string
    T_Sample_extender_module<ModuleTraits>::
    get_name(void)const
    {
      return "Landscape_explorer";
    }

    template <class ModuleTraits>
    boost::program_options::options_description
    T_Sample_extender_module<ModuleTraits>::
    add_options(void)const
    {
      boost::program_options::options_description options("Sample Extender");
      this->m_extender.add_options(options);
      return options;
    }

    template <class ModuleTraits>
    bool
    T_Sample_extender_module<ModuleTraits>::
    check_options(std::string& message)const
    {
      return this->m_extender.check_options(message);
    }

    template <class ModuleTraits>
    std::string
    T_Sample_extender_module<ModuleTraits>::
    get_output_prefix(void)const
    {
      return this->m_extender.get_output_prefix();
    }
    
    template <class ModuleTraits>
    void
    T_Sample_extender_module<ModuleTraits>::
    report(const std::string& prefix)
    {
    }

    template <class ModuleTraits>
    bool
    T_Sample_extender_module<ModuleTraits>::
    is_runnable(void)const
    {
      return true;
    }

  }//end namespace Modules

}//end namespace SBL

#endif
