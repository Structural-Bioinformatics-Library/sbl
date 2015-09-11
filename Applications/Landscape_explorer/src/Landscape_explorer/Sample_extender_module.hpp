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
       Module checking that a sample should be accepted or not,
       Requirements are...
       }
    */
    template <class ModuleTraits>
    class T_Sample_extender_module : public SBL::Modules::Module_base
    {

      //Types

    public:

      typedef T_Sample_extender_module<ModuleTraits>      Self;
      
      typedef SBL::Modules::Module_base                   Base;

      typedef ModuleTraits::Sample_extender               Sample_extender;

      typedef ModuleTraits::FT                            FT;

      typedef ModuleTraits::EL_sample_rep                 EL_sample_rep;

      //Attributes

    private:

      //Parameters

      //Boltzmann constant for acceptance rate in metropolis test.
      static FT               s_Boltz_K;

      //Initial temperature
      static FT               s_init_temperature;

      //Multiplicative factor for modifying the temperature when accepted or rejected.
      static FT               s_lambda_Tmf;

      //Number of consecutive rejects before tuning the temperature.
      static unsigned         s_nb_fails_max;

      //Algorithm

      //Predicate checking if a sample should be accepted or not.
      Sample_extender         m_accept;

      //Temperature at which the sample is checked
      FT                      m_temperature;

      //Input
      
      EL_sample_rep           m_sample;

      //Output

      bool                    m_is_accepted;
      

    public:

      inline T_Sample_extender_module(void);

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

    };//end class T_Sample_extender_module

    //Immplementation

    template <class ModuleTraits>
    T_Sample_extender_module<ModuleTraits>::T_Sample_extender_module(void)
	: Base(),
	  m_accept()
      {
      }


    template <class ModuleTraits>
    void
    T_Sample_extender_module<ModuleTraits>::
    run(bool verbose, std::ostream& out)
    {

    }

    template <class ModuleTraits>
    void
    T_Sample_extender_module<ModuleTraits>::
    statistics(std::ostream& out)
    {

    }

    template <class ModuleTraits>
    T_Sample_extender_module<ModuleTraits>*
    T_Sample_extender_module<ModuleTraits>::
    clone(void)const
    {
      return this;
    }

    template <class ModuleTraits>
    std::string
    T_Sample_extender_module<ModuleTraits>::
    get_name(void)const
    {
      return "Landscape_explorer";
    }

    template <class ModuleTraits>
    bool
    T_Sample_extender_module<ModuleTraits>::
    check_options(std::string& message)const
    {
      return true;
    }

    template <class ModuleTraits>
    std::string
    T_Sample_extender_module<ModuleTraits>::
    get_output_prefix(void)const
    {
      return "";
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
