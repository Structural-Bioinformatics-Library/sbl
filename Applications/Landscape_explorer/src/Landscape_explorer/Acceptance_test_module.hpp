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
    class T_Acceptance_test_module;

    /**
       \sbl_add_package_main_class{Landscape_explorer, T_Acceptance_test_module,
       Module checking that a sample should be accepted or not,
       Requirements are...
       }
    */
    template <class ModuleTraits>
    class T_Acceptance_test_module : public SBL::Modules::Module_base
    {

      //Types

    public:

      typedef T_Acceptance_test_module<ModuleTraits>      Self;
      
      typedef SBL::Modules::Module_base                   Base;

      typedef ModuleTraits::Acceptance_test               Acceptance_test;

      typedef ModuleTraits::FT                            FT;

      typedef ModuleTraits::EL_sample_rep                 EL_sample_rep;
      
      typedef boost::mt19937                              RNG_type;

      enum Acceptance_test_mode
	{
	  METROPOLIS_WITH_TEMPERATURE_TUNING,
	  METROPOLIS_WITH_TEMPERATURE_TUNING_AND_ENERGY_RANGE
	};

      //Attributes

    private:

      //Parameters

      //Mode for accepting a sample
      static Acceptance_test_mode s_accept_mode;

      //Boltzmann constant for acceptance rate in metropolis test.
      static FT                   s_Boltz_K;

      //Initial temperature
      static FT                   s_init_temperature;

      //Multiplicative factor for modifying the temperature when accepted or rejected.
      static FT                   s_lambda_Tmf;

      //Number of consecutive rejects before tuning the temperature.
      static unsigned             s_nb_consecutive_rejects_max;

      //Input
      
      EL_sample_rep               m_ref_sample;
      
      EL_sample_rep               m_new_sample;

      //Output

      bool                        m_is_accepted;

      //Internal

      //Random Number Generator
      RNG_type                    m_rng;

      //Distribution for the random numbers
      boost::uniform_real<>       m_distribution;

      //Dice to roll random numbers
      boost::variate_generator<RNG_type, boost::uniform_real<> > m_dice;

      //Temperature at which the sample is checked
      FT                          m_temperature;

      //Number of consecutive rejects
      unsigned                    m_nb_consecutive_rejects;
      
      bool                        m_is_initialized_energies;

      FT                          m_minimum_energy;

      FT                          m_maximum_energy;

    public:

      inline T_Acceptance_test_module(void);

      //! @}
      //! \name Mandatory Requirements
      //! @{

    public:

      //! \copydoc SBL::Modules::Module_base::run
      inline void run(bool verbose = true, std::ostream& out = std::cout);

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
      inline boost::program_options::options_description add_options(void);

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
      inline bool accept_Metropolis_criterion(const FT& energy_ref, const FT& energy_new)const;

      inline FT get_multiplicative_factor(void)const;

      //Update temperature and delta if necessary depending on the results of acceptance test.
      inline void update_parameters(void);

      //Update maximum and minimum energy for energy range mode.
      inline void update_energy_bounds(const FT& energy);

      //! @}

    };//end class T_Acceptance_test_module

    //Immplementation

    template <class ModuleTraits>
    typename T_Acceptance_test_module<ModuleTraits>::Acceptance_test_mode 
    T_Acceptance_test_module<ModuleTraits>::s_accept_mode = T_Acceptance_test_module<ModuleTraits>::METROPOLIS_WITH_TEMPERATURE_TUNING;

    template <class ModuleTraits>
    typename T_Acceptance_test_module<ModuleTraits>::FT
    T_Acceptance_test_module<ModuleTraits>::s_Boltz_K = 1;

    template <class ModuleTraits>
    typename T_Acceptance_test_module<ModuleTraits>::FT
    T_Acceptance_test_module<ModuleTraits>::s_temperature_init = 2;

    template <class ModuleTraits>
    typename T_Acceptance_test_module<ModuleTraits>::FT
    T_Acceptance_test_module<ModuleTraits>::s_lambda_Tmf = 1;

    template <class ModuleTraits>
    T_Acceptance_test_module<ModuleTraits>::T_Acceptance_test_module(void)
	: Base(),
	  m_rng(std::time(NULL)),
	  m_distribution(boost::uniform_real<>(0,1)),
	  m_dice(boost::variate_generator<RNG_type, boost::uniform_real<> >(this->m_rng, this->m_distribution)),
	  this->m_temperature(0),
	  this->m_nb_consecutive_rejects(0),
	  this->m_is_initialized_energies(false),
	  this->m_minimum_energy(0),
	  this->m_maximum_energy(0)
      {
      }


    template <class ModuleTraits>
    void
    T_Acceptance_test_module<ModuleTraits>::
    run(bool verbose, std::ostream& out)
    {
      assert(SBL::Models::get_sample(this->m_new_sample).has_height());
      assert(SBL::Models::get_sample(this->m_ref_sample).has_height());

      this->update_energy_bounds(SBL::Models::get_sample(this->m_ref_sample).get_height());

      //If the energy of the new sample is leq than the energy of the reference sample, we just accept
      if(SBL::Models::get_sample(this->m_ref_sample).get_height() >= SBL::Models::get_sample(this->m_new_sample).get_height())
	this->m_is_accepted = true;

      //Otherwise, we test Metropolis and tune the parameters
      this->m_is_accepted = this->accept_Metropolis_criterion(SBL::Models::get_sample(this->m_ref_sample).get_height(),
							      SBL::Models::get_sample(this->m_new_sample).get_height());
      this->update_parameters();
      this->update_energy_bounds(SBL::Models::get_sample(this->m_new_sample).get_height());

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

    }

    template <class ModuleTraits>
    T_Acceptance_test_module<ModuleTraits>*
    T_Acceptance_test_module<ModuleTraits>::
    clone(void)const
    {
      return this;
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
	("acceptance-mode", boost::program_options::value<Acceptance_test_mode>(&Self::s_accept_mode)->default_value(METROPOLIS_WITH_TEMPERATURE_TUNING), "Accept mode (0 without energy range, or 1 with energy range).")
        ("Boltzmann-constant", boost::program_options::value<FT>(&Self::s_Boltz_K)->default_value(1), "Boltzmann constant for computing Metropolist criterion (default is 1, i.e ignored).")
        ("temperature-init", boost::program_options::value<FT>(&Self::s_init_temperature)->default_value(2), "Initial temperature")
        ("lambda-tmf", boost::program_options::value<FT>(&Self::s_lambda_Tmf)->default_value(1), "Factor for tuning the temperature (in (0, 1], 1 for no tuning)");

      return options;
    }

    template <class ModuleTraits>
    bool
    T_Acceptance_test_module<ModuleTraits>::
    check_options(std::string& message)const
    {
      return true;
    }

    template <class ModuleTraits>
    std::string
    T_Acceptance_test_module<ModuleTraits>::
    get_output_prefix(void)const
    {
      return "";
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
    typename ModuleTraitse::FT
    T_Acceptance_test_module<ModuleTraits>::
    compute_Metropolis_criterion(const FT& energy_ref, const FT& energy_new)const
    {
      //If the new energy is lower than the reference energy, we always accept (criterion is 1)
      if(energy_ref >= energy_new)
	return 1;
      
      FT delta = energy_new - energy_ref;
      FT expo = delta / (Self::s_Boltz_K*this->m_temperature);
      FT metro = std::exp(-expo);

      assert(metro >= 0 && metro <= 1);
      return metro;
    }

    template <class ModuleTraits>
    bool
    T_Acceptance_test_module<ModuleTraits>::
    accept_Metropolis_criterion(const FT& energy_ref, const FT& energy_new)const
    {
      FT dice = 1;
      switch(this->m_accept_mode)
	{
	case METROPOLIS_WITH_TEMPERATURE_TUNING :
	  {
	    dice = this->m_dice();
	    break;
	  }
	case METROPOLIS_WITH_TEMERATURE_TUNING_AND_ENERGY_RANGE:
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
      switch(this->m_accept_mode)
        {
        case METROPOLIS_WITH_TEMPERATURE_TUNING :
          {
            factor = 1./Self::s_lambda_Tmf;
            break;
          }
        case METROPOLIS_WITH_TEMERATURE_TUNING_AND_ENERGY_RANGE:
          {
	    if(!this->m_is_accepted)
	      {
		FT cost_range = this->m_maximum_energy - this->m_minimum_energy; 
		//From the begining, max and min can be the same: we do not consider the cost range (i.e cost_range is 1)
		if(cost_range <= 0)
		  cost_range = 1;
		FT cost_var = (SBL::Models::get_sample(this->m_new_sample).get_height() -
			       SBL::Models::get_sample(this->m_ref_sample).get_height())/(0.1 * cost_range);
		factor = std::pow(2., cost_var);
	      }
	    else
	      factor = std::pow(2., Self::s_lambda_Tmf);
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
    update_parameters(void)
    {
      FT factor = this->get_multiplicative_factor();
      //If accepted, we decrease the temperature:
      if(this->m_is_accepted)
	{
	  this->m_nb_consecutive_rejects = 0;
	  this->m_temperature *= Self::s_lambda_Tmf;
	}
      //Otherwise we increase the temperature
      else
	{
	  this->m_nb_consecutive_rejects++;
	  if(this->m_nb_consecutive_rejects % Self::s_nb_consecutive_rejects_max == 0)
	    {
	      this->m_temperature /= Self::s_lambda_Tmf;
	    }
	}
    }

    template <class ModuleTraits>
    void
    T_Acceptance_test_module<ModuleTraits>::
    update_energy_bounds(const FT& energy)
    {
      if(this->m_accept_mode != METROPOLIS_WITH_TEMPERATURE_TUNING_AND_ENERGY_RANGE)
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
