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

//TODO : separate:

//-- parameters are removed

//-- insertion is removed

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

    enum Acceptance_test_mode
      {
	METROPOLIS_WITH_TEMPERATURE_TUNING,
	METROPOLIS_WITH_TEMPERATURE_TUNING_PROBA,
	METROPOLIS_WITH_TEMPERATURE_TUNING_AND_ENERGY_RANGE
      };
  }

}

namespace std
{
  inline std::istream& operator>>(std::istream& in, SBL::Modules::Acceptance_test_mode& accept_mode)
  {
    std::string s;
    in >> s;
    if(s.compare("default") == 0)
      accept_mode = SBL::Modules::METROPOLIS_WITH_TEMPERATURE_TUNING;
    if(s.compare("probability") == 0)
      accept_mode = SBL::Modules::METROPOLIS_WITH_TEMPERATURE_TUNING_PROBA;
    else if(s.compare("energy-range") == 0)
      accept_mode = SBL::Modules::METROPOLIS_WITH_TEMPERATURE_TUNING_AND_ENERGY_RANGE;
    else
      {
        assert(false);
      }
    return in;
  }
  inline std::ostream& operator<<(std::ostream& out, const SBL::Modules::Acceptance_test_mode& accept_mode)
  {
    switch(accept_mode)
      {
      case SBL::Modules::METROPOLIS_WITH_TEMPERATURE_TUNING : out << "default"; break;
      case SBL::Modules::METROPOLIS_WITH_TEMPERATURE_TUNING_PROBA : out << "probability"; break;
      case SBL::Modules::METROPOLIS_WITH_TEMPERATURE_TUNING_AND_ENERGY_RANGE : out << "energy-range"; break;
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
      
      typedef boost::mt19937                                           RNG_type;

      //Attributes

    private:

      //Parameters

      //Mode for accepting a sample
      static Acceptance_test_mode s_accept_mode;

      //Boltzmann constant for acceptance rate in metropolis test.
      static FT                   s_Boltz_K;

      //Number of consecutive rejects before tuning the temperature.
      static unsigned             s_nb_consecutive_rejects_max;

      //Number of consecutive tests before tuning the temperature.
      static unsigned             s_nb_consecutive_tests;

      static FT                   s_target_proba_min;
      
      //Input

      Exploration_parameters*     m_parameters;
      
      Exploration_algorithm*      m_explorer;
      
      EL_sample_rep               m_selected_sample;
      
      EL_sample_type*             m_extended_sample;

      //Output

      bool                        m_is_accepted;

      //Internal

      //Random Number Generator
      RNG_type                    m_rng;

      //Distribution for the random numbers
      boost::uniform_real<>       m_distribution;

      //Dice to roll random numbers
      boost::variate_generator
      <RNG_type,
       boost::uniform_real<> >    m_dice;

      //Number of consecutive rejects
      unsigned                    m_nb_consecutive_rejects;

      unsigned                    m_nb_tests;

      unsigned                    m_nb_rejects;
      
      bool                        m_is_initialized_energies;

      FT                          m_minimum_energy;

      FT                          m_maximum_energy;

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

      //Return the Metropolis criterion between 0 (never accept) and 1 (always accept).
      inline FT compute_Metropolis_criterion(const FT& energy_ref, const FT& energy_new)const;

      //Generate a random number in [0, 1] and compare it to the Metropolis criterion.
      inline bool accept_Metropolis_criterion(const FT& energy_ref, const FT& energy_new);

      inline FT get_multiplicative_factor(void)const;

      //Update temperature so as to maintain a probability to accept samples.
      inline void update_parameters_from_probability(void);
      
      //Update temperature if necessary depending on the results of acceptance test.
      inline void update_parameters_default(void);

      //Update maximum and minimum energy for energy range mode.
      inline void update_energy_bounds(const FT& energy);

      //! @}

    };//end class T_Acceptance_test_module

    //Immplementation

    template <class ModuleTraits>
    SBL::Modules::Acceptance_test_mode 
    T_Acceptance_test_module<ModuleTraits>::s_accept_mode = METROPOLIS_WITH_TEMPERATURE_TUNING;

    template <class ModuleTraits>
    typename T_Acceptance_test_module<ModuleTraits>::FT
    T_Acceptance_test_module<ModuleTraits>::s_Boltz_K = 1;

    template <class ModuleTraits>
    unsigned
    T_Acceptance_test_module<ModuleTraits>::s_nb_consecutive_rejects_max = 30;

    template <class ModuleTraits>
    unsigned
    T_Acceptance_test_module<ModuleTraits>::s_nb_consecutive_tests = 30;
    
    template <class ModuleTraits>
    typename T_Acceptance_test_module<ModuleTraits>::FT
    T_Acceptance_test_module<ModuleTraits>::s_target_proba_min = 0.3;

    template <class ModuleTraits>
    T_Acceptance_test_module<ModuleTraits>::T_Acceptance_test_module(void)
	: Base(),
	  m_parameters(NULL),
	  m_explorer(NULL),
	  m_selected_sample(),
	  m_extended_sample(NULL),
	  m_rng(std::time(NULL)),
	  m_distribution(boost::uniform_real<>(0,1)),
	  m_dice(boost::variate_generator<RNG_type, boost::uniform_real<> >(this->m_rng, this->m_distribution)),
	  m_nb_consecutive_rejects(0),
	  m_nb_tests(0),
	  m_nb_rejects(0),
	  m_is_initialized_energies(false),
	  m_minimum_energy(0),
	  m_maximum_energy(0)
      {
      }

    template <class ModuleTraits>
    T_Acceptance_test_module<ModuleTraits>::T_Acceptance_test_module(const Self& other)
      : Base(other),
	m_parameters(other.m_parameters),
	m_explorer(other.m_explorer),
	m_selected_sample(other.m_selected_sample),
	m_extended_sample(other.m_extended_sample),
	m_rng(std::time(NULL)),
	m_distribution(boost::uniform_real<>(0,1)),
	m_dice(boost::variate_generator<RNG_type, boost::uniform_real<> >(this->m_rng, this->m_distribution)),
	m_nb_consecutive_rejects(0),
	m_is_initialized_energies(false),
	m_minimum_energy(0),
	m_maximum_energy(0)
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

    template <class ModuleTraits>
    typename T_Acceptance_test_module<ModuleTraits>::EL_sample_rep&
    T_Acceptance_test_module<ModuleTraits>::
    get_selected_sample(void)
    {
      return this->m_selected_sample;
    }

    template <class ModuleTraits>
    typename T_Acceptance_test_module<ModuleTraits>::EL_sample_type*&
    T_Acceptance_test_module<ModuleTraits>::
    get_extended_sample(void)
    {
      return this->m_extended_sample;
    }


    template <class ModuleTraits>
    void
    T_Acceptance_test_module<ModuleTraits>::
    run(unsigned verbose, std::ostream& out)
    {
      assert(this->m_extended_sample->has_height());
      assert(this->m_explorer->get_sample(this->m_selected_sample)->has_height());

      this->update_energy_bounds(this->m_explorer->get_sample(this->m_selected_sample)->get_height());

      //If the energy of the new sample is leq than the energy of the reference sample, we just accept
      if(this->m_explorer->get_sample(this->m_selected_sample)->get_height() >= this->m_extended_sample->get_height())
	this->m_is_accepted = true;
      else
	{
	  //Otherwise, we test Metropolis and tune the parameters
	  this->m_is_accepted = this->accept_Metropolis_criterion(this->m_explorer->get_sample(this->m_selected_sample)->get_height(),
								  this->m_extended_sample->get_height());
	}
      this->m_nb_tests++;
      
      if(this->m_is_accepted)
	this->m_explorer->insert(*this->m_parameters, this->m_extended_sample);
      else
	this->m_nb_rejects++;

      if(Self::s_accept_mode == METROPOLIS_WITH_TEMPERATURE_TUNING_PROBA)
	this->update_parameters_from_probability();
      else
	this->update_parameters_default();

      if(this->m_is_accepted)
	this->update_energy_bounds(this->m_extended_sample->get_height());
	
      // //record the new temperature
      // this->m_temperatures.push_back(this->m_temperature);
      
      //Tmf_divisions is equal to the number of registered temperatures.
      //Tmf_divisions += 1;
    
      //  else
      //Otherwise, we tune the parameters if not accepted
      //increment the failure counter and the overall rejection counter
      // this->m_nb_rejected++;
      //record the new temperature	  	
      // this->m_temperatures.push_back(this->m_temperature);
      //Tmf_multiplications += 1;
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
	("acceptance-mode", boost::program_options::value<Acceptance_test_mode>(&Self::s_accept_mode)->default_value(METROPOLIS_WITH_TEMPERATURE_TUNING), "Accept mode:\n   -- default\n   -- probability\n   -- energy-range")
	("nb-reject-max", boost::program_options::value<unsigned>(&Self::s_nb_consecutive_rejects_max)->default_value(30), "Number of consecutive rejects before updating the temperature (mode default).")
	("proba-accept", boost::program_options::value<FT>(&Self::s_target_proba_min)->default_value(0.3), "Probability to accept a sample.")
	("nb-tests-tuning", boost::program_options::value<unsigned>(&Self::s_nb_consecutive_tests)->default_value(30), "Number of consecutive tests before tuning the temperature (mode probability).")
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
      if(Self::s_accept_mode != METROPOLIS_WITH_TEMPERATURE_TUNING)
	oss << "_amode_" << Self::s_accept_mode << "_";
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

    template <class ModuleTraits>
    typename ModuleTraits::FT
    T_Acceptance_test_module<ModuleTraits>::
    compute_Metropolis_criterion(const FT& energy_ref, const FT& energy_new)const
    {
      //If the new energy is lower than the reference energy, we always accept (criterion is 1)
      if(energy_ref >= energy_new)
	return 1;
      
      FT delta = energy_new - energy_ref;
      FT expo = delta / (Self::s_Boltz_K*this->m_parameters->get_temperature(*this->m_explorer));
      FT metro = std::exp(-expo);
      assert(metro >= 0 && metro <= 1);
      return metro;
    }

    template <class ModuleTraits>
    bool
    T_Acceptance_test_module<ModuleTraits>::
    accept_Metropolis_criterion(const FT& energy_ref, const FT& energy_new)
    {
      FT dice = 1;
      switch(Self::s_accept_mode)
	{
	case METROPOLIS_WITH_TEMPERATURE_TUNING :
	  {
	    dice = this->m_dice();
	    break;
	  }
	case METROPOLIS_WITH_TEMPERATURE_TUNING_PROBA :
	  {
	    dice = this->m_dice();
	    break;
	  }
	case METROPOLIS_WITH_TEMPERATURE_TUNING_AND_ENERGY_RANGE :
	  {
	    dice = 0.5;
	    break;
	  }
	default:
	  assert(false);
	}

      return this->compute_Metropolis_criterion(energy_ref, energy_new) > dice;
    }

    template <class ModuleTraits>
    typename T_Acceptance_test_module<ModuleTraits>::FT
    T_Acceptance_test_module<ModuleTraits>::
    get_multiplicative_factor(void)const
    {      
      FT factor = 1;
      switch(Self::s_accept_mode)
        {
        case METROPOLIS_WITH_TEMPERATURE_TUNING :
          {
            factor = 1./this->m_parameters->get_lambda_Tmf(*this->m_explorer);
            break;
          }
        case METROPOLIS_WITH_TEMPERATURE_TUNING_PROBA :
          {
            factor = 1./this->m_parameters->get_lambda_Tmf(*this->m_explorer);
            break;
          }
        case METROPOLIS_WITH_TEMPERATURE_TUNING_AND_ENERGY_RANGE:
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
		factor = std::pow(2., this->m_parameters->get_lambda_Tmf(*this->m_explorer));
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
    T_Acceptance_test_module<ModuleTraits>::
    update_parameters_from_probability(void)
    {      
      if(this->m_nb_tests > 0 && this->m_nb_tests % Self::s_nb_consecutive_tests == 0)
	{
	  FT factor = this->get_multiplicative_factor();
	  FT p = (FT)(this->m_nb_tests - this->m_nb_rejects)/(FT)this->m_nb_tests;
	  if(p > Self::s_target_proba_min)
	    this->m_parameters->set_temperature(*this->m_explorer, this->m_parameters->get_temperature(*this->m_explorer) / factor);
	  else
	    this->m_parameters->set_temperature(*this->m_explorer, this->m_parameters->get_temperature(*this->m_explorer) * factor);
	}
    }

    template <class ModuleTraits>
    void
    T_Acceptance_test_module<ModuleTraits>::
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
	  if(this->m_nb_consecutive_rejects % Self::s_nb_consecutive_rejects_max == 0)
	    {
	      this->m_parameters->set_temperature(*this->m_explorer, this->m_parameters->get_temperature(*this->m_explorer) * factor);
	    }
	}
      
      this->m_parameters->update_after_acceptance_test(*this->m_explorer, this->m_selected_sample);
    }

    template <class ModuleTraits>
    void
    T_Acceptance_test_module<ModuleTraits>::
    update_energy_bounds(const FT& energy)
    {
      if(Self::s_accept_mode != METROPOLIS_WITH_TEMPERATURE_TUNING_AND_ENERGY_RANGE)
	return;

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
