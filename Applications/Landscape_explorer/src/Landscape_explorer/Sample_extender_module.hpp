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


/**
   \file Sample_extender_module.hpp

   \brief Module for extending a selected sample using a given moveset strategy.

   \author Frederic Cazals and Tom Dreyfus and Christine Roth

*/



#ifndef _SBL_MODULES_MODULE_BASE_HPP_
#include <SBL/Modules/Module_base.hpp>
#endif

#ifndef _SBL_MODELS_MOVESET_ATOMIC_HPP_
#include <SBL/Models/Moveset_atomic.hpp>
#endif

#ifndef _SBL_MODELS_MOVESET_GLOBAL_HPP_
#include <SBL/Models/Moveset_global.hpp>
#endif

#ifndef _SBL_MODELS_MOVESET_INTERPOLATION_HPP_
#include <SBL/Models/Moveset_interpolation.hpp>
#endif

#ifndef _BOOST_FORMAT_HPP_
#define _BOOST_FORMAT_HPP_
#include <boost/format.hpp>
#endif

#ifndef _BOOST_SERIALIZATION_NVP_HPP_
#define _BOOST_SERIALIZATION_NVP_HPP_
#include <boost/serialization/nvp.hpp>
#endif

#ifndef _SBL_MODELS_CONFORMATION_TRAITS_HPP_
#include <SBL/CSB/Conformation_traits.hpp>
#endif

namespace SBL
{

  namespace Modules
  {
    
    //List of classes
    template <class ModuleTraits>
    class T_Sample_extender_module;
    
    enum Moveset_mode : unsigned
      {
#ifdef IS_SAMPLE_MOLECULE
	MOVESET_ATOMIC,
#endif
        MOVESET_INTERPOLATION,
	MOVESET_GLOBAL
      };
  }
}

namespace std
{
  inline std::istream& operator>>(std::istream& in, SBL::Modules::Moveset_mode& moveset_mode)
  {
    std::string s;
    in >> s;
#ifdef IS_SAMPLE_MOLECULE
    if(s.compare("atomic") == 0)
      moveset_mode = SBL::Modules::MOVESET_ATOMIC;
    else
#endif
      if(s.compare("interpolation") == 0)
      moveset_mode = SBL::Modules::MOVESET_INTERPOLATION;
    else
      if(s.compare("global") == 0)
      moveset_mode = SBL::Modules::MOVESET_GLOBAL;
    else
      {
        assert(false);
      }
    return in;
  }
  inline std::ostream& operator<<(std::ostream& out, const SBL::Modules::Moveset_mode& moveset_mode)
  {
    switch(moveset_mode)
      {
#ifdef IS_SAMPLE_MOLECULE
      case SBL::Modules::MOVESET_ATOMIC : out << "atomic"; break;
#endif
      case SBL::Modules::MOVESET_INTERPOLATION : out << "interpolation"; break;
      case SBL::Modules::MOVESET_GLOBAL : out << "global"; break;
      default : assert(false);
      }
    return out;
  }
}



namespace SBL
{

  namespace Modules
  {

    /**
       \sbl_add_package_internal_class{Landscape_explorer,

       \class T_Sample_extender_module

       \brief  Module for extending a selected sample using a given moveset strategy.

       \details Module for extending a selected sample using a given
       moveset strategy. The macro IS_SAMPLE_MOLECULE is a boolean
       checking if a sample is a molecular conformation\, i.e having
       3N coordinates where N is the number of particles. In such a
       case\, in addition to global and interpolated moveset\, the
       atomic moveset is also available

       \tparam ModuleTraits Traits class defining the types Exploration_parameters\, Exploration_algorithm\, Sample_extender\, Distance and EL_sample_type.
       }
    */
    template <class ModuleTraits>
    class T_Sample_extender_module : public SBL::Modules::Module_base
    {

      //Types

    public:

      typedef T_Sample_extender_module<ModuleTraits>                   Self;
      
      typedef SBL::Modules::Module_base                                Base;

      typedef typename ModuleTraits::Exploration_parameters     Exploration_parameters;
      
      typedef typename ModuleTraits::Exploration_algorithm  Exploration_algorithm;
      
      typedef typename Exploration_algorithm::Sample_extender Sample_extender;
      
      typedef typename ModuleTraits::Distance_function                 Distance;

      typedef typename Exploration_algorithm::EL_sample_rep EL_sample_rep;
      
      typedef typename ModuleTraits::EL_sample_type                    EL_sample_type;

  typedef SBL::CSB::T_Conformation_traits<EL_sample_type>                                     Conformation_traits;
  typedef typename Conformation_traits::FT                                                     FT;
      
#ifdef IS_SAMPLE_MOLECULE
      typedef SBL::Models::T_Moveset_atomic<EL_sample_type>            Moveset_atomic;
#endif
      typedef SBL::Models::T_Moveset_global<EL_sample_type>            Moveset_global;

      class Distance_for_moveset;
      
      typedef SBL::Models::T_Moveset_interpolation<EL_sample_type,
						   Distance_for_moveset> Moveset_interpolation;

      //Attributes
      //! \name Attributes
      //! @{
    private:

      //Input

      Exploration_parameters*    m_parameters;
      
      Exploration_algorithm* m_explorer;

      //Output

      EL_sample_type*                   m_extended_sample;

      //Internal

      std::vector<EL_sample_type*>      m_extended_samples;

      Sample_extender*                  m_sample_extender;

#ifdef IS_SAMPLE_MOLECULE
      Moveset_atomic                    m_moveset_atomic;
#endif
      
      Moveset_global                    m_moveset_global;

      Moveset_interpolation             m_moveset_interpolation;

      //Parameters

      static Moveset_mode               s_moveset_mode;

    public:

      inline T_Sample_extender_module(void);

      inline T_Sample_extender_module(const Self& other);

      inline ~T_Sample_extender_module(void);
      

      //! @}
      //! \name Accessors 
      //! @{

    public:

      inline Exploration_parameters*& get_exploration_parameters(void);

      inline Exploration_algorithm*& get_exploration_algorithm(void);

      inline EL_sample_type*& get_extended_sample(void);

      inline void set_extender(Sample_extender& extender);
      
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

    private:

      inline EL_sample_type* get_moveset(void);

      //! @}

    };//end class T_Sample_extender_module

    //Implementation

    
    template <class ModuleTraits>
    class T_Sample_extender_module<ModuleTraits>::Distance_for_moveset
    {
    public:
      typedef EL_sample_type            Point;

      typedef SBL::CSB::T_Conformation_traits<EL_sample_type>                                     Conformation_traits;
      typedef typename Conformation_traits::FT                                                     FT;
      inline FT operator()(const Point& p, const Point& q)const
      {
	return Distance()(&p, &q);
      }
    };//end class Distance_for_moveset
        
    template <class ModuleTraits>
    Moveset_mode 
    T_Sample_extender_module<ModuleTraits>::s_moveset_mode = MOVESET_GLOBAL;

    template <class ModuleTraits>
    T_Sample_extender_module<ModuleTraits>::T_Sample_extender_module(void)
	: Base(),
	  m_parameters(NULL),
	  m_explorer(NULL),
	  m_extended_sample(),
	  m_extended_samples(),
	  m_sample_extender(NULL)
	  
      {
      }

    template <class ModuleTraits>
    T_Sample_extender_module<ModuleTraits>::T_Sample_extender_module(const Self& other)
      : Base(other),
	m_parameters(other.m_parameters),
	m_explorer(other.m_explorer),
	m_extended_sample(NULL),
	m_extended_samples(),
	m_sample_extender(NULL)
    {
    }
    
    template <class ModuleTraits>
    T_Sample_extender_module<ModuleTraits>::~T_Sample_extender_module(void)
    {
      while(this->m_extended_samples.empty())
	{
	  delete this->m_extended_samples.back();
	  this->m_extended_samples.pop_back();
	}
    }

    template <class ModuleTraits>
    typename T_Sample_extender_module<ModuleTraits>::Exploration_parameters*&
    T_Sample_extender_module<ModuleTraits>::
    get_exploration_parameters(void)
    {
      return this->m_parameters;
    }
    
    template <class ModuleTraits>
    typename T_Sample_extender_module<ModuleTraits>::Exploration_algorithm*&
    T_Sample_extender_module<ModuleTraits>::
    get_exploration_algorithm(void)
    {
      return this->m_explorer;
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
    set_extender(Sample_extender& extender)
    {
      this->m_sample_extender = &extender;
    }      

    template <class ModuleTraits>
    void
    T_Sample_extender_module<ModuleTraits>::
    run(unsigned verbose, std::ostream& out)
    {
      this->m_extended_sample = this->get_moveset();
      this->m_extended_samples.push_back(this->m_extended_sample);
    }
    
    template <class ModuleTraits>
    void
    T_Sample_extender_module<ModuleTraits>::
    statistics(std::ostream& out)
    {
      out << "Height of extended sample: " << Conformation_traits::get_height(*this->m_extended_sample) << std::endl;
      out << "Displace delta: " << this->m_parameters->get_displace_delta(*this->m_explorer) << std::endl;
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
    add_options(void)
    {
      boost::program_options::options_description options("Sample Extender");

      std::string moveset_mode_helper = "Extender mode:";
      moveset_mode_helper += "\n   -- global";
#ifdef IS_SAMPLE_MOLECULE
      moveset_mode_helper += "\n   -- atomic";
#endif
      moveset_mode_helper += "\n   -- interpolation";
      
      options.add_options()      
	("moveset-mode", boost::program_options::value<Moveset_mode>(&Self::s_moveset_mode)->default_value(MOVESET_GLOBAL), moveset_mode_helper.c_str());
      this->m_sample_extender->add_options(options);
      return options;
    }

    template <class ModuleTraits>
    bool
    T_Sample_extender_module<ModuleTraits>::
    check_options(std::string& message)const
    {
      return this->m_sample_extender->check_options(message);
    }

    template <class ModuleTraits>
    std::string
    T_Sample_extender_module<ModuleTraits>::
    get_output_prefix(void)const
    {
      std::ostringstream oss;
      if(Self::s_moveset_mode != MOVESET_GLOBAL)
	oss << "_moveset-mode_" << Self::s_moveset_mode << "_";

      std::string prefix = oss.str() + this->m_sample_extender->get_output_prefix();
      while(prefix.find_first_of('.') != std::string::npos)
	prefix.replace(prefix.find_first_of('.'), 1, "dot");
      
      return prefix;  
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

    template <class ModuleTraits>
    typename T_Sample_extender_module<ModuleTraits>::EL_sample_type*
    T_Sample_extender_module<ModuleTraits>::
    get_moveset(void)
    {
      switch(Self::s_moveset_mode)
	{
#ifdef IS_SAMPLE_MOLECULE
	case MOVESET_ATOMIC        : return (*this->m_sample_extender)(*this->m_explorer, *this->m_parameters, this->m_moveset_atomic); break;
#endif
	case MOVESET_GLOBAL        :return (*this->m_sample_extender)(*this->m_explorer, *this->m_parameters, this->m_moveset_global); break;
	  
	case MOVESET_INTERPOLATION :
	  {
	    if(this->m_explorer->get_last_generated_sample() != NULL)
	      this->m_moveset_interpolation.set_reference_conformation(*this->m_explorer->get_last_generated_sample());
	    return (*this->m_sample_extender)(*this->m_explorer, *this->m_parameters, this->m_moveset_interpolation);
	    break;
	  }
	default                     : assert(false);
	}

      return NULL;
    }

  }//end namespace Modules

}//end namespace SBL

#endif
