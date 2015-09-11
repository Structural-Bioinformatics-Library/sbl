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

      //! @}

    };//end class T_Acceptance_test_module

    //Immplementation

    template <class ModuleTraits>
    T_Acceptance_test_module<ModuleTraits>::T_Acceptance_test_module(void)
	: Base(),
	  m_rng(std::time(NULL)),
	  m_distribution(boost::uniform_real<>(0,1)),
	  m_dice(boost::variate_generator<RNG_type, boost::uniform_real<> >(this->m_rng, this->m_distribution)),
	  this->m_temperature(0),
	  this->m_nb_consecutive_rejects(0)
      {
      }


    template <class ModuleTraits>
    void
    T_Acceptance_test_module<ModuleTraits>::
    run(bool verbose, std::ostream& out)
    {
      assert(SBL::Models::get_sample(this->m_new_sample).has_height());
      assert(SBL::Models::get_sample(this->m_ref_sample).has_height());

      //If the energy of the new sample is leq than the energy of the reference sample, we just accept
      if(SBL::Models::get_sample(this->m_ref_sample).get_height() >= SBL::Models::get_sample(this->m_new_sample).get_height())
	this->m_is_accepted = true;

      //Otherwise, we tune the parameters if accepted
      else if(this->accept_Metropolis_criterion(SBL::Models::get_sample(this->m_ref_sample).get_height(),
						SBL::Models::get_sample(this->m_new_sample).get_height()))
	{
	  this->m_is_accepted = true;
	  
	  //reset failure counter
	  this->m_nb_consecutive_rejects = 0;
	  
	  //decrease the temperature
	  this->m_temperature  *= Self::s_lambda_Tmf;
	  // //record the new temperature
	  // this->m_temperatures.push_back(this->m_temperature);

	  //Tmf_divisions is equal to the number of registered temperatures.
	  //Tmf_divisions += 1;
	}
      else
      //Otherwise, we tune the parameters if not accepted
	{
	  this->m_is_accepted = false;
	  
	  //increment the failure counter and the overall rejection counter
	  // this->m_nb_rejected++;
	  this->m_nb_consecutive_rejects++;
	  
	  if(this->m_nb_consecutive_rejects >= Self::s_nb_consecutive_rejects_max)
	    {
	      this->m_nb_consecutive_rejects = 0;
	      
	      //increase the temperature
	      this->m_temperature /= Self::s_lambda_Tmf;
	      //record the new temperature	  	
	      // this->m_temperatures.push_back(this->m_temperature);
	      //Tmf_multiplications += 1;
	    }	  
	}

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
      return this->compute_Metropolis_criterion(energy_ref, energy_new) > this->m_dice();
    }
  
  }//end namespace Modules

}//end namespace SBL

#endif
