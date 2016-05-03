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

#ifndef _EXPLORATION_PARAMETERS_UPDATE_MODULE_HPP_
#define _EXPLORATION_PARAMETERS_UPDATE_MODULE_HPP_

/**
   \file Exploration_parameters_update_module.hpp

   \brief Module for tuning the exploration parameters after the acceptance test.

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

//TODO : Metropolis update from simulated annealing (always decrease
//temperature at a fixed number of steps , accepted or rejected)

namespace SBL
{

  namespace Modules
  {
    
    //List of classes
    template <class ModuleTraits>
    class T_Exploration_parameters_update_module;

    enum Temperature_tuning_mode
      {
	TEMPERATURE_TUNING,
	TEMPERATURE_TUNING_PROBA,
	TEMPERATURE_TUNING_AND_ENERGY_RANGE
      };
  }

}

namespace std
{
  inline std::istream& operator>>(std::istream& in, SBL::Modules::Temperature_tuning_mode& temperature_tuning_mode)
  {
    std::string s;
    in >> s;
    std::cout << s << std::endl;
    if(s.compare("default") == 0)
      temperature_tuning_mode = SBL::Modules::TEMPERATURE_TUNING;
    else if(s.compare("probability") == 0)
      temperature_tuning_mode = SBL::Modules::TEMPERATURE_TUNING_PROBA;
    else if(s.compare("energy-range") == 0)
      temperature_tuning_mode = SBL::Modules::TEMPERATURE_TUNING_AND_ENERGY_RANGE;
    else
      {
        assert(false);
      }
    return in;
  }
  inline std::ostream& operator<<(std::ostream& out, const SBL::Modules::Temperature_tuning_mode& temperature_tuning_mode)
  {
    switch(temperature_tuning_mode)
      {
      case SBL::Modules::TEMPERATURE_TUNING : out << "default"; break;
      case SBL::Modules::TEMPERATURE_TUNING_PROBA : out << "probability"; break;
      case SBL::Modules::TEMPERATURE_TUNING_AND_ENERGY_RANGE : out << "energy-range"; break;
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

       \class T_Exploration_parameters_update_module

       \brief Module for tuning the exploration parameters after the acceptance test.

       \details Module for tuning the exploration parameters after the acceptance test.

       \tparam ModuleTraits Traits class defining the types Exploration_parameters\, Exploration_algorithm\, EL_sample_type and FT.
       }
    */
    template <class ModuleTraits>
    class T_Exploration_parameters_update_module : public SBL::Modules::Module_base
    {

      //Types

    public:

      typedef T_Exploration_parameters_update_module<ModuleTraits>     Self;
      
      typedef SBL::Modules::Module_base                                Base;

      typedef typename ModuleTraits::Exploration_parameters            Exploration_parameters;
      
      typedef typename ModuleTraits::Exploration_algorithm             Exploration_algorithm;

      typedef typename ModuleTraits::FT                                FT;

      typedef typename ModuleTraits::EL_sample_type                    EL_sample_type;

      typedef typename Exploration_algorithm::EL_sample_rep            EL_sample_rep;
      
      //Attributes

    private:

      //Parameters

      //Mode for tuning the parameters
      static Temperature_tuning_mode s_temperature_tuning_mode;

      //Number of consecutive rejects before tuning the temperature.
      static unsigned             s_temperature_max_reject;

      //Number of consecutive tests before tuning the temperature.
      static unsigned             s_nb_consecutive_tests;

      static FT                   s_target_proba_acceptance;
      
      //Input

      Exploration_parameters*     m_parameters;
      
      Exploration_algorithm*      m_explorer;
      
      EL_sample_rep               m_selected_sample;
      
      EL_sample_type*             m_extended_sample;

      bool                        m_is_accepted;

      //Internal

      //Number of consecutive rejects
      unsigned                    m_nb_consecutive_rejects;

      unsigned                    m_nb_tests;

      unsigned                    m_nb_rejects;
      
      bool                        m_is_initialized_energies;

      FT                          m_minimum_energy;

      FT                          m_maximum_energy;

    public:

      inline T_Exploration_parameters_update_module(void);

      inline T_Exploration_parameters_update_module(const Self& other);
      

      //! @}
      //! \name Accessors 
      //! @{

    public:

      inline Exploration_parameters*& get_exploration_parameters(void);

      inline Exploration_algorithm*& get_exploration_algorithm(void);

      inline EL_sample_rep& get_selected_sample(void);

      inline EL_sample_type*& get_extended_sample(void);

      inline bool& get_is_accepted(void);
      
      static inline Temperature_tuning_mode get_temperature_tuning_mode(void);
      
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
      //! \name Internal
      //! @{

    private:

      inline FT get_multiplicative_factor(void)const;

      //Update temperature so as to maintain a probability to accept samples.
      inline void update_parameters_from_probability(void);
      
      //Update temperature if necessary depending on the results of acceptance test.
      inline void update_parameters_default(void);

      //Update maximum and minimum energy for energy range mode.
      inline void update_energy_bounds(const FT& energy);

      //! @}

    };//end class T_Exploration_parameters_update_module

    //Immplementation

    template <class ModuleTraits>
    SBL::Modules::Temperature_tuning_mode 
    T_Exploration_parameters_update_module<ModuleTraits>::s_temperature_tuning_mode = TEMPERATURE_TUNING;

    template <class ModuleTraits>
    unsigned
    T_Exploration_parameters_update_module<ModuleTraits>::s_temperature_max_reject = 30;

    template <class ModuleTraits>
    unsigned
    T_Exploration_parameters_update_module<ModuleTraits>::s_nb_consecutive_tests = 30;
    
    template <class ModuleTraits>
    typename T_Exploration_parameters_update_module<ModuleTraits>::FT
    T_Exploration_parameters_update_module<ModuleTraits>::s_target_proba_acceptance = 0.3;

    template <class ModuleTraits>
    T_Exploration_parameters_update_module<ModuleTraits>::T_Exploration_parameters_update_module(void)
	: Base(),
	  m_parameters(NULL),
	  m_explorer(NULL),
	  m_selected_sample(),
	  m_extended_sample(NULL),
	  m_is_accepted(false),
	  m_nb_consecutive_rejects(0),
	  m_nb_tests(0),
	  m_nb_rejects(0),
	  m_is_initialized_energies(false),
	  m_minimum_energy(0),
	  m_maximum_energy(0)
      {
      }

    template <class ModuleTraits>
    T_Exploration_parameters_update_module<ModuleTraits>::T_Exploration_parameters_update_module(const Self& other)
      : Base(other),
	m_parameters(other.m_parameters),
	m_explorer(other.m_explorer),
	m_selected_sample(other.m_selected_sample),
	m_extended_sample(other.m_extended_sample),
	m_is_accepted(other.m_is_accepted),
	m_nb_consecutive_rejects(0),
	m_is_initialized_energies(false),
	m_minimum_energy(0),
	m_maximum_energy(0)
    {
    }

    template <class ModuleTraits>
    typename T_Exploration_parameters_update_module<ModuleTraits>::Exploration_parameters*&
    T_Exploration_parameters_update_module<ModuleTraits>::
    get_exploration_parameters(void)
    {
      return this->m_parameters;
    }
    
    template <class ModuleTraits>
    typename T_Exploration_parameters_update_module<ModuleTraits>::Exploration_algorithm*&
    T_Exploration_parameters_update_module<ModuleTraits>::
    get_exploration_algorithm(void)
    {
      return this->m_explorer;
    }

    template <class ModuleTraits>
    typename T_Exploration_parameters_update_module<ModuleTraits>::EL_sample_rep&
    T_Exploration_parameters_update_module<ModuleTraits>::
    get_selected_sample(void)
    {
      return this->m_selected_sample;
    }

    template <class ModuleTraits>
    typename T_Exploration_parameters_update_module<ModuleTraits>::EL_sample_type*&
    T_Exploration_parameters_update_module<ModuleTraits>::
    get_extended_sample(void)
    {
      return this->m_extended_sample;
    }

    template <class ModuleTraits>
    bool&
    T_Exploration_parameters_update_module<ModuleTraits>::
    get_is_accepted(void)
    {
      return this->m_is_accepted;
    }

    template <class ModuleTraits>
    Temperature_tuning_mode
    T_Exploration_parameters_update_module<ModuleTraits>::
    get_temperature_tuning_mode(void)
    {
      return Self::s_temperature_tuning_mode;
    }
      
    template <class ModuleTraits>
    void
    T_Exploration_parameters_update_module<ModuleTraits>::
    run(unsigned verbose, std::ostream& out)
    {
      assert(this->m_extended_sample->has_height());
      assert(this->m_explorer->get_sample(this->m_selected_sample)->has_height());

      if(!this->m_is_initialized_energies &&
	 Self::s_temperature_tuning_mode == TEMPERATURE_TUNING_AND_ENERGY_RANGE)
	this->update_energy_bounds(this->m_explorer->get_sample(this->m_selected_sample)->get_height());
      
      this->m_nb_tests++;
            
      if(!this->m_is_accepted)
	this->m_nb_rejects++;

      if(Self::s_temperature_tuning_mode == TEMPERATURE_TUNING_PROBA)
	this->update_parameters_from_probability();
      else
	this->update_parameters_default();

      if(this->m_is_accepted &&
	 Self::s_temperature_tuning_mode == TEMPERATURE_TUNING_AND_ENERGY_RANGE)
	this->update_energy_bounds(this->m_extended_sample->get_height());
    }

    template <class ModuleTraits>
    void
    T_Exploration_parameters_update_module<ModuleTraits>::
    statistics(std::ostream& out)
    {
    }

    template <class ModuleTraits>
    T_Exploration_parameters_update_module<ModuleTraits>*
    T_Exploration_parameters_update_module<ModuleTraits>::
    clone(void)const
    {
      return new Self(*this);
    }

    template <class ModuleTraits>
    std::string
    T_Exploration_parameters_update_module<ModuleTraits>::
    get_name(void)const
    {
      return "Landscape_explorer";
    }

    template <class ModuleTraits>
    boost::program_options::options_description
    T_Exploration_parameters_update_module<ModuleTraits>::
    add_options(void)const
    {
      boost::program_options::options_description options("Update Parameters");

      options.add_options()
	("temperature-tuning-mode", boost::program_options::value<Temperature_tuning_mode>(&Self::s_temperature_tuning_mode)->default_value(TEMPERATURE_TUNING), "Temperature tuning mode:\n   -- default\n   -- probability\n   -- energy-range")
	("temperature-max-reject", boost::program_options::value<unsigned>(&Self::s_temperature_max_reject)->default_value(30), "Number of consecutive rejects before updating the temperature (mode default).")
	("target-proba-acceptance", boost::program_options::value<FT>(&Self::s_target_proba_acceptance)->default_value(0.3, "0.3"), "Probability to accept a sample.")
	("nb-tests-tuning", boost::program_options::value<unsigned>(&Self::s_nb_consecutive_tests)->default_value(30), "Number of consecutive tests before tuning the temperature (mode probability).");

      return options;
    }

    template <class ModuleTraits>
    bool
    T_Exploration_parameters_update_module<ModuleTraits>::
    check_options(std::string& message)const
    {
      return true;
    }

    template <class ModuleTraits>
    std::string
    T_Exploration_parameters_update_module<ModuleTraits>::
    get_output_prefix(void)const
    {
      std::ostringstream oss;
      if(Self::s_temperature_tuning_mode != TEMPERATURE_TUNING)
	oss << "_temperature_tuning_mode_" << Self::s_temperature_tuning_mode << "_";
      std::string prefix = oss.str();
      while(prefix.find_first_of('.') != std::string::npos)
       	prefix.replace(prefix.find_first_of('.'), 1, "_dot_");
      return prefix;
    }

    template <class ModuleTraits>
    void
    T_Exploration_parameters_update_module<ModuleTraits>::
    report(const std::string& prefix)
    {
    }

    template <class ModuleTraits>
    bool
    T_Exploration_parameters_update_module<ModuleTraits>::
    is_runnable(void)const
    {
      return true;
    }

    template <class ModuleTraits>
    typename T_Exploration_parameters_update_module<ModuleTraits>::FT
    T_Exploration_parameters_update_module<ModuleTraits>::
    get_multiplicative_factor(void)const
    {      
      FT factor = 1;
      switch(Self::s_temperature_tuning_mode)
        {
        case TEMPERATURE_TUNING :
          {
            factor = 1./this->m_parameters->get_lambda_T(*this->m_explorer);
            break;
          }
        case TEMPERATURE_TUNING_PROBA :
          {
            factor = 1./this->m_parameters->get_lambda_T(*this->m_explorer);
            break;
          }
        case TEMPERATURE_TUNING_AND_ENERGY_RANGE:
          {
	    if(this->m_is_accepted)
	      {
		FT cost_range = this->m_maximum_energy - this->m_minimum_energy; 
		//From the begining, max and min can be the same: we do not consider the cost range (i.e cost_range is 1)
		if(cost_range <= 0)
		  cost_range = 1;
		FT cost_var = (this->m_extended_sample->get_height() -
			       this->m_explorer->get_sample(this->m_selected_sample)->get_height())/(0.1 * cost_range);
		factor = std::pow(2., cost_var);
	      }
	    else
	      {
		factor = std::pow(2., this->m_parameters->get_lambda_T(*this->m_explorer));
	      }
            break;
          }
        default:
          assert(false);
        }

      return factor;

    }

    template <class ModuleTraits>
    void
    T_Exploration_parameters_update_module<ModuleTraits>::
    update_parameters_from_probability(void)
    {      
      if(this->m_nb_tests > 0 && this->m_nb_tests % Self::s_nb_consecutive_tests == 0)
	{
	  FT factor = this->get_multiplicative_factor();
	  FT p = (FT)(this->m_nb_tests - this->m_nb_rejects)/(FT)this->m_nb_tests;
	  if(p > Self::s_target_proba_acceptance)
	    this->m_parameters->set_temperature(*this->m_explorer, this->m_parameters->get_temperature(*this->m_explorer) / factor);
	  else
	    this->m_parameters->set_temperature(*this->m_explorer, this->m_parameters->get_temperature(*this->m_explorer) * factor);
	}
    }

    template <class ModuleTraits>
    void
    T_Exploration_parameters_update_module<ModuleTraits>::
    update_parameters_default(void)
    {	
      FT factor = this->get_multiplicative_factor();
      	
      //If accepted, we decrease the temperature:
      if(this->m_is_accepted)
	{
	  this->m_nb_consecutive_rejects = 0;
	  if(this->m_parameters->get_temperature(*this->m_explorer) / factor > 0)
	    this->m_parameters->set_temperature(*this->m_explorer, this->m_parameters->get_temperature(*this->m_explorer) / factor);
	}
      //Otherwise we increase the temperature
      else
	{
	  this->m_nb_consecutive_rejects++;
	  if(this->m_nb_consecutive_rejects % Self::s_temperature_max_reject == 0)
	    {
	      this->m_parameters->set_temperature(*this->m_explorer, this->m_parameters->get_temperature(*this->m_explorer) * factor);
	    }
	}
      
      this->m_parameters->update_after_tuning(*this->m_explorer, this->m_selected_sample);
    }

    template <class ModuleTraits>
    void
    T_Exploration_parameters_update_module<ModuleTraits>::
    update_energy_bounds(const FT& energy)
    {
      assert(Self::s_temperature_tuning_mode == TEMPERATURE_TUNING_AND_ENERGY_RANGE);
	
      if(!this->m_is_initialized_energies)
	{
	  this->m_minimum_energy = energy;
	  this->m_maximum_energy = energy;
	  this->m_is_initialized_energies = true;
	}
      else
	{
	  if(this->m_minimum_energy > energy)
	    this->m_minimum_energy = energy;
	  if(this->m_maximum_energy < energy)
	    this->m_maximum_energy = energy;
	}
      
    }
  
  }//end namespace Modules

}//end namespace SBL

#endif
