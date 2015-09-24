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

#include <boost/random.hpp>

#include <boost/generator_iterator.hpp>

#include <boost/math/distributions/normal.hpp>

#include "boost/date_time/posix_time/posix_time.hpp"

#include <limits>


namespace SBL
{

  namespace Modules
  {
    
    //List of classes
    template <class ModuleTraits>
    class T_Sample_extender_module;
    
    enum Sample_extender_mode
      {
#ifdef IS_SAMPLE_MOLECULE
	EXTENDER_ATOMIC,
#endif
#ifdef LANDSCAPE_EXPLORER_WITH_GENERATED_SAMPLE
        EXTENDER_INTERPOLATION,
#endif
	EXTENDER_GLOBAL
      };
  }
}

namespace std
{
  inline std::istream& operator>>(std::istream& in, SBL::Modules::Sample_extender_mode& extender_mode)
  {
    std::string s;
    in >> s;
#ifdef IS_SAMPLE_MOLECULE
    if(s.compare("atomic") == 0)
      extender_mode = SBL::Modules::EXTENDER_ATOMIC;
    else
      #endif
#ifdef LANDSCAPE_EXPLORER_WITH_GENERATED_SAMPLE
      if(s.compare("interpolation") == 0)
      extender_mode = SBL::Modules::EXTENDER_INTERPOLATION;
    else
#endif
      if(s.compare("global") == 0)
      extender_mode = SBL::Modules::EXTENDER_GLOBAL;
    else
      {
        assert(false);
      }
    return in;
  }
  inline std::ostream& operator<<(std::ostream& out, const SBL::Modules::Sample_extender_mode& extender_mode)
  {
    switch(extender_mode)
      {
#ifdef IS_SAMPLE_MOLECULE
      case SBL::Modules::EXTENDER_ATOMIC : out << "atomic"; break;
#endif
#ifdef LANDSCAPE_EXPLORER_WITH_GENERATED_SAMPLE
      case SBL::Modules::EXTENDER_INTERPOLATION : out << "interpolation"; break;
#endif
      case SBL::Modules::EXTENDER_GLOBAL : out << "global"; break;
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
      
      typedef typename ModuleTraits::Distance_function                 Distance;

      typedef typename Sampled_landscape_data_structure::EL_sample_rep EL_sample_rep;
      
      typedef typename ModuleTraits::EL_sample_type                    EL_sample_type;

      typedef typename EL_sample_type::FT                              FT;

      typedef boost::mt19937                                           RNG_type;

      //Attributes

    private:


      //Input

      Landscape_explorer_parameters*    m_parameters;
      
      Sampled_landscape_data_structure* m_landscape;
      
      EL_sample_rep                     m_selected_sample;

      //Output

      EL_sample_type*                   m_extended_sample;

      //Internal

      std::vector<EL_sample_type*>            m_extended_samples;

      Distance                                m_distance;

#ifdef LANDSCAPE_EXPLORER_WITH_QUENCH
      unsigned                                m_nb_attempts;

      unsigned                                m_nb_fails_delta;
#endif

      //Random Number Generator
      RNG_type                                m_rng;

      //Distribution for the random numbers
      boost::uniform_real<>                   m_distribution_uniform;
      boost::normal_distribution<>            m_distribution_normal;

      //Dice to roll random numbers
      boost::variate_generator<RNG_type, boost::uniform_real<> > m_dice_uniform;
      boost::variate_generator<RNG_type, boost::normal_distribution<> > m_dice_normal;

      //Parameters

      static Sample_extender_mode       s_extender_mode;

#ifdef LANDSCAPE_EXPLORER_WITH_QUENCH
      static unsigned                   s_adaptative_stepsize;

      static FT                         s_target_proba_min;

      static FT                         s_tau_Dmf;
#endif

    public:

      inline T_Sample_extender_module(void);

      inline T_Sample_extender_module(const Self& other);

      inline ~T_Sample_extender_module(void);
      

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

    private:

#ifdef LANDSCAPE_EXPLORER_WITH_QUENCH
      inline bool are_identical(EL_sample_type* p, EL_sample_type* q)const;

      inline FT get_new_displace_delta()const;
#endif

      template <class OutputIterator>
      inline OutputIterator make_uniform_displace(const FT& delta, OutputIterator out);

      template <class OutputIterator>
      inline OutputIterator make_uniform_displace_on_sphere(const FT& delta, OutputIterator out);
      
#ifdef IS_SAMPLE_MOLECULE
      inline EL_sample_type* get_moveset_atomic(void);
#endif
      
#ifdef LANDSCAPE_EXPLORER_WITH_GENERATED_SAMPLE
      inline EL_sample_type* get_moveset_interpolation(void);
#endif
      
      inline EL_sample_type* get_moveset_global(void);

      inline EL_sample_type* get_moveset(void);

      //! @}

    };//end class T_Sample_extender_module

    //Immplementation

    template <class ModuleTraits>
    Sample_extender_mode 
    T_Sample_extender_module<ModuleTraits>::s_extender_mode = EXTENDER_GLOBAL;

#ifdef LANDSCAPE_EXPLORER_WITH_QUENCH
    template <class ModuleTraits>
    unsigned
    T_Sample_extender_module<ModuleTraits>::s_adaptative_stepsize = 0;
    
    template <class ModuleTraits>
    typename T_Sample_extender_module<ModuleTraits>::FT
    T_Sample_extender_module<ModuleTraits>::s_target_proba_min = 0.8;
    
    template <class ModuleTraits>
    typename T_Sample_extender_module<ModuleTraits>::FT
    T_Sample_extender_module<ModuleTraits>::s_tau_Dmf = 0.95;
#endif

    template <class ModuleTraits>
    T_Sample_extender_module<ModuleTraits>::T_Sample_extender_module(void)
	: Base(),
	  m_parameters(NULL),
	  m_landscape(NULL),
	  m_selected_sample(),
	  m_extended_sample(),
	  m_extended_samples(),
	  m_distance(),
#ifdef LANDSCAPE_EXPLORER_WITH_QUENCH
	  m_nb_attempts(0),
	  m_nb_fails_delta(0),
#endif
	  m_rng(std::time(NULL)),
	  m_distribution_uniform(boost::uniform_real<>(0,1)),
	  m_distribution_normal(),
	  m_dice_uniform(boost::variate_generator<RNG_type, boost::uniform_real<> >(this->m_rng, this->m_distribution_uniform)),
	  m_dice_normal(boost::variate_generator<RNG_type, boost::normal_distribution<> >(this->m_rng, this->m_distribution_normal))
      {
      }

    template <class ModuleTraits>
    T_Sample_extender_module<ModuleTraits>::T_Sample_extender_module(const Self& other)
      : Base(other),
	m_parameters(other.m_parameters),
	m_landscape(other.m_landscape),
	m_selected_sample(other.m_selected_sample),
	m_extended_sample(NULL),
	m_extended_samples(),
	m_distance(),
#ifdef LANDSCAPE_EXPLORER_WITH_QUENCH
	m_nb_attempts(0),
	m_nb_fails_delta(0),
#endif
	m_rng(std::time(NULL)),
	m_distribution_uniform(boost::uniform_real<>(0,1)),
	m_distribution_normal(),
	m_dice_uniform(boost::variate_generator<RNG_type, boost::uniform_real<> >(this->m_rng, this->m_distribution_uniform)),
	m_dice_normal(boost::variate_generator<RNG_type, boost::normal_distribution<> >(this->m_rng, this->m_distribution_normal))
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
      EL_sample_type* e;
	
#ifdef LANDSCAPE_EXPLORER_WITH_QUENCH
      if(Self::s_adaptative_stepsize > 0)
	{
	  EL_sample_type* q = NULL;
	  while(q == NULL)
	    {
	      e = this->get_moveset();
	      q = this->m_landscape->get_quenched_sample(e);
	      q = e;

	      this->m_nb_attempts++;
	      
	      if(q == NULL)
		continue;

	      if(this->are_identical(this->m_landscape->get_sample(this->m_selected_sample), q))
		{
		  delete q;
		  q = NULL;
		  this->m_nb_fails_delta++;
		  this->m_parameters->set_displace_delta(*this->m_landscape, this->get_new_displace_delta());
		}
	    }
	  
	}
      else
#endif
	{
	  e = this->get_moveset();
	}
      
      this->m_extended_sample = e;
    }
    
    template <class ModuleTraits>
    void
    T_Sample_extender_module<ModuleTraits>::
    statistics(std::ostream& out)
    {
      out << "Height of extended sample: " << this->m_extended_sample->get_height() << std::endl;
      out << "Displace delta: " << this->m_parameters->get_displace_delta(*this->m_landscape) << std::endl;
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

      std::string extend_mode_helper = "Extender mode:";
      extend_mode_helper += "\n   -- global";
#ifdef IS_SAMPLE_MOLECULE
      extend_mode_helper += "\n   -- atomic";
#endif
#ifdef LANDSCAPE_EXPLORER_WITH_GENERATED_SAMPLE
      extend_mode_helper += "\n   -- interpolation";
#endif
      
      options.add_options()      
	("extender-mode", boost::program_options::value<Sample_extender_mode>(&Self::s_extender_mode)->default_value(EXTENDER_GLOBAL), extend_mode_helper.c_str())
#ifdef LANDSCAPE_EXPLORER_WITH_QUENCH
	("adaptative-stepsize", boost::program_options::value<unsigned>(&Self::s_adaptative_stepsize)->default_value(0)->implicit_value(30), "Adapt the step size each N fails to extend (default is 0, i.e no adaptation).")
	("proba-stepsize", boost::program_options::value<FT>(&Self::s_target_proba_min)->default_value(0.8), "Probability to change the step size each N fails to extend.")
	("tau-Dmf", boost::program_options::value<FT>(&Self::s_tau_Dmf)->default_value(0.95), "Multiplicative factor when changing the step size.")
#endif
	;
      return options;
    }

    template <class ModuleTraits>
    bool
    T_Sample_extender_module<ModuleTraits>::
    check_options(std::string& message)const
    {
      std::ostringstream oss;
#ifdef LANDSCAPE_EXPLORER_WITH_QUENCH
      if(Self::s_target_proba_min < 0 || Self::s_target_proba_min > 1)
	{
	  oss << "Error: probability of changing step size should be in [0, 1] but is set to " << Self::s_target_proba_min << " !";
	  message = oss.str();
	  return false;
	}
      if(Self::s_tau_Dmf <= 0 || Self::s_tau_Dmf > 1)
	{
	  oss << "Error: tau Dmf should be in (0, 1] but is set to " << Self::s_tau_Dmf << " !";
	  message = oss.str();
	  return false;
	}
#endif
      return true;
    }

    template <class ModuleTraits>
    std::string
    T_Sample_extender_module<ModuleTraits>::
    get_output_prefix(void)const
    {
      std::ostringstream oss;
      if(Self::s_extender_mode != EXTENDER_GLOBAL)
	oss << "_emode_" << Self::s_extender_mode << "_";
#ifdef LANDSCAPE_EXPLORER_WITH_QUENCH
      if(Self::s_adaptative_stepsize > 0)
	oss << "_stepsize_" << Self::s_adaptative_stepsize << "_";
      if(Self::s_target_proba_min != 0.8)
	oss << "_proba_stepsize_" << Self::s_target_proba_min << "_";
      if(Self::s_tau_Dmf != 0.95)
	oss << "_tau_Dmf_" << Self::s_tau_Dmf << "_";
#endif

      std::string prefix = oss.str();
      while(prefix.find_first_of('.') != std::string::npos)
	prefix.replace(prefix.find_first_of('.'), 1, "_dot_");
      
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
    
#ifdef LANDSCAPE_EXPLORER_WITH_QUENCH
    template <class ModuleTraits>
    bool
    T_Sample_extender_module<ModuleTraits>::
    are_identical(EL_sample_type* p, EL_sample_type* q)const
    {
      return Sampled_landscape_data_structure::Sample_selector::are_identical(*this->m_landscape, p, q);
    }
    
    template <class ModuleTraits>
    typename T_Sample_extender_module<ModuleTraits>::FT
    T_Sample_extender_module<ModuleTraits>::
    get_new_displace_delta(void)const
    {
      if(this->m_nb_attempts % Self::s_adaptative_stepsize == 0)
	{
	  FT proba = 1 - (double)this->m_nb_fails_delta / (double) this->m_nb_attempts;
	  if(proba < Self::s_target_proba_min)
	    return this->m_parameters->get_displace_delta(*this->m_landscape) / Self::s_tau_Dmf;
	  else
	    return this->m_parameters->get_displace_delta(*this->m_landscape) * Self::s_tau_Dmf;
	}
      return this->m_parameters->get_displace_delta(*this->m_landscape);
    }
#endif
 
    template <class ModuleTraits>
    template <class OutputIterator>
    OutputIterator
    T_Sample_extender_module<ModuleTraits>::
    make_uniform_displace(const FT& delta, OutputIterator out)
    {
      for(unsigned i = 0; i < this->m_landscape->get_sample(this->m_selected_sample)->dimension()/3; i++)
	{
	  FT u1 = this->m_dice_uniform();
	  FT u2 = this->m_dice_uniform();
	  FT z = 2*u1 - 1;

	  *out = (*this->m_landscape->get_sample(this->m_selected_sample))[3*i]   + delta*(CGAL::sqrt(1 - z*z) * std::cos(2*CGAL_PI*u2));
	  *out = (*this->m_landscape->get_sample(this->m_selected_sample))[3*i+1] + delta*(CGAL::sqrt(1 - z*z) * std::sin(2*CGAL_PI*u2));
	  *out = (*this->m_landscape->get_sample(this->m_selected_sample))[3*i+2] + z;
	}

      return out;
    }
 
    template <class ModuleTraits>
    template <class OutputIterator>
    OutputIterator
    T_Sample_extender_module<ModuleTraits>::
    make_uniform_displace_on_sphere(const FT& delta, OutputIterator out)
    {
      std::vector<FT> displaces;
      for(unsigned i = 0; i < this->m_landscape->get_sample(this->m_selected_sample)->dimension(); i++)
	displaces.push_back(this->m_dice_normal());

      FT squared_norm = 0;
      for(unsigned i = 0; i < this->m_landscape->get_sample(this->m_selected_sample)->dimension(); i++)
	squared_norm += displaces[i]*displaces[i];
      
      FT norm = CGAL::sqrt(squared_norm);

      for(unsigned i = 0; i < this->m_landscape->get_sample(this->m_selected_sample)->dimension(); i++)
	*out = (*this->m_landscape->get_sample(this->m_selected_sample))[i] + delta * displaces[i]/norm;
	
      return out;
    }
    
#ifdef IS_SAMPLE_MOLECULE
    template <class ModuleTraits>
    typename T_Sample_extender_module<ModuleTraits>::EL_sample_type*
    T_Sample_extender_module<ModuleTraits>::
    get_moveset_atomic(void)
    {
      std::vector<FT> coordinates;
      this->make_uniform_displace(this->m_parameters->get_displace_delta(this->m_landscape), std::back_inserter(coordinates));
      this->m_extended_samples.push_back(new EL_sample_type(coordinates.size(), coordinates.begin() ,coordinates.end()));
      return this->m_extended_samples.back();
    }
#endif

#ifdef LANDSCAPE_EXPLORER_WITH_GENERATED_SAMPLE
    template <class ModuleTraits>
    typename T_Sample_extender_module<ModuleTraits>::EL_sample_type*
    T_Sample_extender_module<ModuleTraits>::
    get_moveset_interpolation(void)
    {
      //for the first iteration, there is no last generated sample,                                                                      
      //but it is not necessary since we can extend in any direction                                                                       
      //because we have only the initial point. We have to treat this                                                                      
      //special case.
      EL_sample_type* direction;
      if(this->m_extended_samples.empty())
	return this->get_moveset_global();
      else
	{
	  direction = this->m_landscape->get_last_generated_sample();
	}

      FT distance = this->m_distance(this->m_landscape->get_sample(this->m_selected_sample), direction);
      assert(distance > 0);
      typename CGAL::Cartesian_d<FT>::Vector_d v = (direction->get_point() - this->m_landscape->get_sample(this->m_selected_sample)->get_point())/ (distance / this->m_parameters->get_displace_delta(this->m_landscape));
      typename CGAL::Cartesian_d<FT>::Point_d  interpolated = this->m_landscape->get_sample(this->m_selected_sample)->get_point() + v;

      this->m_extended_samples.push_back(new EL_sample_type(interpolated.dimension(), interpolated.cartesian_begin(), interpolated.cartesian_end()));
      return this->m_extended_samples.back();
    }
#endif
    
    template <class ModuleTraits>
    typename T_Sample_extender_module<ModuleTraits>::EL_sample_type*
    T_Sample_extender_module<ModuleTraits>::
    get_moveset_global(void)
    {
      std::vector<FT> coordinates;
      this->make_uniform_displace_on_sphere(this->m_parameters->get_displace_delta(this->m_landscape), std::back_inserter(coordinates));
      this->m_extended_samples.push_back(new EL_sample_type(coordinates.size(), coordinates.begin(), coordinates.end()));
      return this->m_extended_samples.back();
    }

    template <class ModuleTraits>
    typename T_Sample_extender_module<ModuleTraits>::EL_sample_type*
    T_Sample_extender_module<ModuleTraits>::
    get_moveset(void)
    {
      switch(Self::s_extender_mode)
	{
#ifdef IS_SAMPLE_MOLECULE
	case EXTENDER_ATOMIC        : return this->get_moveset_atomic(); break;
#endif
	case EXTENDER_GLOBAL        : return this->get_moveset_global(); break;
#ifdef LANDSCAPE_EXPLORER_WITH_GENERATED_SAMPLE
	case EXTENDER_INTERPOLATION : return this->get_moveset_interpolation(); break;
#endif
	default                     : assert(false);
	}
    }

  }//end namespace Modules

}//end namespace SBL

#endif
