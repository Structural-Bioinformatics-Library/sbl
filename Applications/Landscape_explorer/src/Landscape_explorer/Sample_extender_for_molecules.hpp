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

#ifndef _SAMPLE_EXTENDER_FOR_MOLECULES_HPP_
#define _SAMPLE_EXTENDER_FOR_MOLECULES_HPP_

#include <boost/format.hpp>

#include <boost/serialization/nvp.hpp>

#include <boost/random.hpp>

#include <boost/generator_iterator.hpp>

#include <boost/math/distributions/normal.hpp>

#include "boost/date_time/posix_time/posix_time.hpp"

#include <limits>


namespace SBL
{

  namespace Models
  {
    
    //List of classes
    template <class LandscapeExplorerDataStructure, class LandscapeExplorerParameters, class Distance>
    class T_Sample_extender_for_molecules;

    enum Sample_extender_mode
      {
#ifdef IS_SAMPLE_MOLECULE
	EXTENDER_ATOMIC,
#endif
        EXTENDER_INTERPOLATION,
	EXTENDER_GLOBAL
      };
  }
}

namespace std
{
  inline std::istream& operator>>(std::istream& in, SBL::Models::Sample_extender_mode& extender_mode)
  {
    std::string s;
    in >> s;
#ifdef IS_SAMPLE_MOLECULE
    if(s.compare("atomic") == 0)
      extender_mode = SBL::Models::EXTENDER_ATOMIC;
    else
      #endif
      if(s.compare("interpolation") == 0)
      extender_mode = SBL::Models::EXTENDER_INTERPOLATION;
    else if(s.compare("global") == 0)
      extender_mode = SBL::Models::EXTENDER_GLOBAL;
    else
      {
        assert(false);
      }
    return in;
  }
  inline std::ostream& operator<<(std::ostream& out, const SBL::Models::Sample_extender_mode& extender_mode)
  {
    switch(extender_mode)
      {
#ifdef IS_SAMPLE_MOLECULE
      case SBL::Models::EXTENDER_ATOMIC : out << "atomic"; break;
#endif
      case SBL::Models::EXTENDER_INTERPOLATION : out << "interpolation"; break;
      case SBL::Models::EXTENDER_GLOBAL : out << "global"; break;
      default : assert(false);
      }
    return out;
  }
}


namespace SBL
{
  namespace Models
  {

    /**
       \sbl_add_package_main_class{Landscape_explorer, T_Sample_extender_for_molecules,
       Module generating a sample by extension to a given one
       Requirements are...

       }
    */
    template <class LandscapeExplorerDataStructure, class LandscapeExplorerParameters, class Distance>
    class T_Sample_extender_for_molecules
    {

      //Types

    public:

      typedef T_Sample_extender_for_molecules<LandscapeExplorerDataStructure, LandscapeExplorerParameters, Distance> Self;
      
      typedef typename LandscapeExplorerDataStructure::EL_sample_type EL_sample_type;

      typedef typename LandscapeExplorerDataStructure::EL_sample_rep  EL_sample_rep;

      typedef typename LandscapeExplorerDataStructure::FT             FT;

      typedef boost::mt19937                                          RNG_type;
      
      //Attributes

    private:

      std::vector<EL_sample_type*>            m_extended_samples;

      Distance                                m_distance;

      unsigned                                m_nb_attempts;

      unsigned                                m_nb_fails_delta;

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

      static unsigned                   s_adaptative_stepsize;

      static FT                         s_target_proba_min;

      static FT                         s_tau_Dmf;
      
    public:

      inline T_Sample_extender_for_molecules(void);

      inline ~T_Sample_extender_for_molecules(void);

      inline EL_sample_type* operator()(LandscapeExplorerDataStructure& landscape, LandscapeExplorerParameters& parameters, EL_sample_rep s);

      inline void add_options(boost::program_options::options_description& options)const;
      
      bool check_options(std::string& message)const;
    
      std::string get_output_prefix(void)const;
      
      inline void statistics(LandscapeExplorerDataStructure& landscape, LandscapeExplorerParameters& parameters, std::ostream& out)const;

    private:

      inline bool are_identical(LandscapeExplorerDataStructure& landscape, EL_sample_type* p, EL_sample_type* q)const;

      inline FT get_new_displace_delta(LandscapeExplorerDataStructure& landscape, LandscapeExplorerParameters& parameters)const;

      template <class OutputIterator>
      inline OutputIterator make_uniform_displace(const FT& delta, EL_sample_type* s, OutputIterator out);

      template <class OutputIterator>
      inline OutputIterator make_uniform_displace_on_sphere(const FT& delta, EL_sample_type* s, OutputIterator out);
      
#ifdef IS_SAMPLE_MOLECULE
      inline EL_sample_type* get_moveset_atomic(LandscapeExplorerDataStructure& landscape, LandscapeExplorerParameters& parameters, EL_sample_rep s);
#endif
      
      inline EL_sample_type* get_moveset_interpolation(LandscapeExplorerDataStructure& landscape, LandscapeExplorerParameters& parameters, EL_sample_rep s);

      inline EL_sample_type* get_moveset_global(LandscapeExplorerDataStructure& landscape, LandscapeExplorerParameters& parameters, EL_sample_rep s);

      inline EL_sample_type* get_moveset(LandscapeExplorerDataStructure& landscape, LandscapeExplorerParameters& parameters, EL_sample_rep s);

      //! @}

    };//end class T_Sample_extender_for_molecules

    //Immplementation

    template <class LandscapeExplorerDataStructure, class LandscapeExplorerParameters, class Distance>
    Sample_extender_mode 
    T_Sample_extender_for_molecules<LandscapeExplorerDataStructure, LandscapeExplorerParameters, Distance>::
#ifdef IS_SAMPLE_MOLECULE
    s_extender_mode = EXTENDER_ATOMIC;
#else
    s_extender_mode = EXTENDER_GLOBAL;    
#endif

    template <class LandscapeExplorerDataStructure, class LandscapeExplorerParameters, class Distance>
    unsigned
    T_Sample_extender_for_molecules<LandscapeExplorerDataStructure, LandscapeExplorerParameters, Distance>::s_adaptative_stepsize = 0;
    
    template <class LandscapeExplorerDataStructure, class LandscapeExplorerParameters, class Distance>
    typename T_Sample_extender_for_molecules<LandscapeExplorerDataStructure, LandscapeExplorerParameters, Distance>::FT
    T_Sample_extender_for_molecules<LandscapeExplorerDataStructure, LandscapeExplorerParameters, Distance>::s_target_proba_min = 0.8;
    
    template <class LandscapeExplorerDataStructure, class LandscapeExplorerParameters, class Distance>
    typename T_Sample_extender_for_molecules<LandscapeExplorerDataStructure, LandscapeExplorerParameters, Distance>::FT
    T_Sample_extender_for_molecules<LandscapeExplorerDataStructure, LandscapeExplorerParameters, Distance>::s_tau_Dmf = 0.95;
      
    template <class LandscapeExplorerDataStructure, class LandscapeExplorerParameters, class Distance>
    T_Sample_extender_for_molecules<LandscapeExplorerDataStructure, LandscapeExplorerParameters, Distance>::
    T_Sample_extender_for_molecules(void)
      : m_extended_samples(),
	m_distance(),
	m_nb_attempts(0),
	m_nb_fails_delta(0),
	m_rng(std::time(NULL)),
	m_distribution_uniform(boost::uniform_real<>(0,1)),
	m_distribution_normal(),
	m_dice_uniform(boost::variate_generator<RNG_type, boost::uniform_real<> >(this->m_rng, this->m_distribution_uniform)),
	m_dice_normal(boost::variate_generator<RNG_type, boost::normal_distribution<> >(this->m_rng, this->m_distribution_normal))
    {
    }
    
    template <class LandscapeExplorerDataStructure, class LandscapeExplorerParameters, class Distance>
    T_Sample_extender_for_molecules<LandscapeExplorerDataStructure, LandscapeExplorerParameters, Distance>::
    ~T_Sample_extender_for_molecules(void)
    {
      while(this->m_extended_samples.empty())
	{
	  delete this->m_extended_samples.back();
	  this->m_extended_samples.pop_back();
	}
    }

    template <class LandscapeExplorerDataStructure, class LandscapeExplorerParameters, class Distance>
    typename T_Sample_extender_for_molecules<LandscapeExplorerDataStructure, LandscapeExplorerParameters, Distance>::EL_sample_type*
    T_Sample_extender_for_molecules<LandscapeExplorerDataStructure, LandscapeExplorerParameters, Distance>::
    operator()(LandscapeExplorerDataStructure& landscape, LandscapeExplorerParameters& parameters, EL_sample_rep s)
    {
      EL_sample_type* e;
	
      if(Self::s_adaptative_stepsize > 0)
	{
	  EL_sample_type* q = NULL;
	  while(q == NULL)
	    {
	      e = this->get_moveset(landscape, parameters, s);
#ifdef LANDSCAPE_EXPLORER_WITH_QUENCH
	      q = landscape.get_quenched_sample(e);
#else
	      q = e;
#endif

	      this->m_nb_attempts++;
	      
	      if(q == NULL)
		continue;

	      if(this->are_identical(landscape, landscape.get_sample(s), q))
		{
		  delete q;
		  q = NULL;
		  this->m_nb_fails_delta++;
		  parameters.set_displace_delta(landscape, this->get_new_displace_delta(landscape, parameters));
		}
	    }
	  
	}
      else
	{
	  e = this->get_moveset(landscape, parameters, s);
	}
      
      return e;
    }

    template <class LandscapeExplorerDataStructure, class LandscapeExplorerParameters, class Distance>
    void
    T_Sample_extender_for_molecules<LandscapeExplorerDataStructure, LandscapeExplorerParameters, Distance>::
    add_options(boost::program_options::options_description& options)const
    {
      options.add_options()
#ifdef IS_SAMPLE_MOLECULE
	("extender-mode", boost::program_options::value<Sample_extender_mode>(&Self::s_extender_mode)->default_value(EXTENDER_ATOMIC), "Extender mode:\n   -- atomic\n   -- interpolation\n   -- global")
#else
	("extender-mode", boost::program_options::value<Sample_extender_mode>(&Self::s_extender_mode)->default_value(EXTENDER_GLOBAL), "Extender mode:\n   -- global\n   -- interpolation")
#endif
	("adaptative-stepsize", boost::program_options::value<unsigned>(&Self::s_adaptative_stepsize)->default_value(0)->implicit_value(30), "Adapt the step size each N fails to extend (default is 0, i.e no adaptation).")
	("proba-stepsize", boost::program_options::value<FT>(&Self::s_target_proba_min)->default_value(0.8), "Probability to change the step size each N fails to extend.")
	("tau-Dmf", boost::program_options::value<FT>(&Self::s_tau_Dmf)->default_value(0.95), "Multiplicative factor when changing the step size.");
    }

    template <class LandscapeExplorerDataStructure, class LandscapeExplorerParameters, class Distance>
    bool
    T_Sample_extender_for_molecules<LandscapeExplorerDataStructure, LandscapeExplorerParameters, Distance>::
    check_options(std::string& message)const
    {
      std::ostringstream oss;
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
      return true;
    }
    
    template <class LandscapeExplorerDataStructure, class LandscapeExplorerParameters, class Distance>
    std::string
    T_Sample_extender_for_molecules<LandscapeExplorerDataStructure, LandscapeExplorerParameters, Distance>::
    get_output_prefix(void)const
    {
      std::ostringstream oss;
#ifdef IS_SAMPLE_MOLECULE
      if(Self::s_extender_mode != EXTENDER_ATOMIC)
#else
      if(Self::s_extender_mode != EXTENDER_GLOBAL)
#endif
	oss << "_emode_" << Self::s_extender_mode << "_";
      if(Self::s_adaptative_stepsize > 0)
	oss << "_stepsize_" << Self::s_adaptative_stepsize << "_";
      if(Self::s_target_proba_min != 0.8)
	oss << "_proba_stepsize_" << Self::s_target_proba_min << "_";
      if(Self::s_tau_Dmf != 0.95)
	oss << "_tau_Dmf_" << Self::s_tau_Dmf << "_";

      std::string prefix = oss.str();
      while(prefix.find_first_of('.') != std::string::npos)
	prefix.replace(prefix.find_first_of('.'), 1, "_dot_");
      
      return prefix;      
    }
    
    template <class LandscapeExplorerDataStructure, class LandscapeExplorerParameters, class Distance>
    void
    T_Sample_extender_for_molecules<LandscapeExplorerDataStructure, LandscapeExplorerParameters, Distance>::
    statistics(LandscapeExplorerDataStructure& landscape, LandscapeExplorerParameters& parameters, std::ostream& out)const
    {
      out << "Displace delta: " << parameters.get_displace_delta(landscape) << std::endl;
    }
    
    template <class LandscapeExplorerDataStructure, class LandscapeExplorerParameters, class Distance>
    bool
    T_Sample_extender_for_molecules<LandscapeExplorerDataStructure, LandscapeExplorerParameters, Distance>::
    are_identical(LandscapeExplorerDataStructure& landscape, EL_sample_type* p, EL_sample_type* q)const
    {
      return LandscapeExplorerDataStructure::Sample_selector::are_identical(landscape, p, q);
    }
    
    template <class LandscapeExplorerDataStructure, class LandscapeExplorerParameters, class Distance>
    typename T_Sample_extender_for_molecules<LandscapeExplorerDataStructure, LandscapeExplorerParameters, Distance>::FT
    T_Sample_extender_for_molecules<LandscapeExplorerDataStructure, LandscapeExplorerParameters, Distance>::
    get_new_displace_delta(LandscapeExplorerDataStructure& landscape, LandscapeExplorerParameters& parameters)const
    {
      if(this->m_nb_attempts % Self::s_adaptative_stepsize == 0)
	{
	  FT proba = 1 - (double)this->m_nb_fails_delta / (double) this->m_nb_attempts;
	  if(proba < Self::s_target_proba_min)
	    return parameters.get_displace_delta(landscape) / Self::s_tau_Dmf;
	  else
	    return parameters.get_displace_delta(landscape) * Self::s_tau_Dmf;
	}
      return parameters.get_displace_delta(landscape);
    }
 
    template <class LandscapeExplorerDataStructure, class LandscapeExplorerParameters, class Distance>
    template <class OutputIterator>
    OutputIterator
    T_Sample_extender_for_molecules<LandscapeExplorerDataStructure, LandscapeExplorerParameters, Distance>::
    make_uniform_displace(const FT& delta, EL_sample_type* s, OutputIterator out)
    {
      for(unsigned i = 0; i < s->dimension()/3; i++)
	{
	  FT u1 = this->m_dice_uniform();
	  FT u2 = this->m_dice_uniform();
	  FT z = 2*u1 - 1;

	  *out = (*s)[3*i]   + delta*(CGAL::sqrt(1 - z*z) * std::cos(2*CGAL_PI*u2));
	  *out = (*s)[3*i+1] + delta*(CGAL::sqrt(1 - z*z) * std::sin(2*CGAL_PI*u2));
	  *out = (*s)[3*i+2] + z;
	}

      return out;
    }
 
    template <class LandscapeExplorerDataStructure, class LandscapeExplorerParameters, class Distance>
    template <class OutputIterator>
    OutputIterator
    T_Sample_extender_for_molecules<LandscapeExplorerDataStructure, LandscapeExplorerParameters, Distance>::
    make_uniform_displace_on_sphere(const FT& delta, EL_sample_type* s, OutputIterator out)
    {
      std::vector<FT> displaces;
      for(unsigned i = 0; i < s->dimension(); i++)
	displaces.push_back(this->m_dice_normal());

      FT squared_norm = 0;
      for(unsigned i = 0; i < s->dimension(); i++)
	squared_norm += displaces[i]*displaces[i];
      
      FT norm = CGAL::sqrt(squared_norm);

      for(unsigned i = 0; i < s->dimension(); i++)
	*out = (*s)[i] + delta * displaces[i]/norm;
	
      return out;
    }
    
#ifdef IS_SAMPLE_MOLECULE
    template <class LandscapeExplorerDataStructure, class LandscapeExplorerParameters, class Distance>
    typename T_Sample_extender_for_molecules<LandscapeExplorerDataStructure, LandscapeExplorerParameters, Distance>::EL_sample_type*
    T_Sample_extender_for_molecules<LandscapeExplorerDataStructure, LandscapeExplorerParameters, Distance>::
    get_moveset_atomic(LandscapeExplorerDataStructure& landscape, LandscapeExplorerParameters& parameters, EL_sample_rep s)
    {
      std::vector<FT> coordinates;
      this->make_uniform_displace(parameters.get_displace_delta(landscape), landscape.get_sample(s), std::back_inserter(coordinates));
      this->m_extended_samples.push_back(new EL_sample_type(coordinates.size(), coordinates.begin() ,coordinates.end()));
      return this->m_extended_samples.back();
    }
#endif

    template <class LandscapeExplorerDataStructure, class LandscapeExplorerParameters, class Distance>
    typename T_Sample_extender_for_molecules<LandscapeExplorerDataStructure, LandscapeExplorerParameters, Distance>::EL_sample_type*
    T_Sample_extender_for_molecules<LandscapeExplorerDataStructure, LandscapeExplorerParameters, Distance>::
    get_moveset_interpolation(LandscapeExplorerDataStructure& landscape, LandscapeExplorerParameters& parameters, EL_sample_rep s)
    {
      //for the first iteration, there is no last generated sample,                                                                      
      //but it is not necessary since we can extend in any direction                                                                       
      //because we have only the initial point. We have to treat this                                                                      
      //special case.
      EL_sample_type* direction;
      if(this->m_extended_samples.empty())
	return this->get_moveset_global(landscape, parameters, s);
      else
	{
#ifdef LANDSCAPE_EXPLORER_WITH_GENERATED_SAMPLE
	  direction = landscape.get_last_generated_sample();
#else
	  return this->get_moveset_global(landscape, parameters, s);
#endif
	}

      FT distance = this->m_distance(landscape.get_sample(s), direction);
      assert(distance > 0);
      typename CGAL::Cartesian_d<FT>::Vector_d v = (direction->get_point() - landscape.get_sample(s)->get_point())/ (distance / parameters.get_displace_delta(landscape));
      typename CGAL::Cartesian_d<FT>::Point_d  interpolated = landscape.get_sample(s)->get_point() + v;

      this->m_extended_samples.push_back(new EL_sample_type(interpolated.dimension(), interpolated.cartesian_begin(), interpolated.cartesian_end()));
      return this->m_extended_samples.back();
    }

    template <class LandscapeExplorerDataStructure, class LandscapeExplorerParameters, class Distance>
    typename T_Sample_extender_for_molecules<LandscapeExplorerDataStructure, LandscapeExplorerParameters, Distance>::EL_sample_type*
    T_Sample_extender_for_molecules<LandscapeExplorerDataStructure, LandscapeExplorerParameters, Distance>::
    get_moveset_global(LandscapeExplorerDataStructure& landscape, LandscapeExplorerParameters& parameters, EL_sample_rep s)
    {
      std::vector<FT> coordinates;
      this->make_uniform_displace_on_sphere(parameters.get_displace_delta(landscape), landscape.get_sample(s), std::back_inserter(coordinates));
      this->m_extended_samples.push_back(new EL_sample_type(coordinates.size(), coordinates.begin(), coordinates.end()));
      return this->m_extended_samples.back();
    }

    template <class LandscapeExplorerDataStructure, class LandscapeExplorerParameters, class Distance>
    typename T_Sample_extender_for_molecules<LandscapeExplorerDataStructure, LandscapeExplorerParameters, Distance>::EL_sample_type*
    T_Sample_extender_for_molecules<LandscapeExplorerDataStructure, LandscapeExplorerParameters, Distance>::
    get_moveset(LandscapeExplorerDataStructure& landscape, LandscapeExplorerParameters& parameters, EL_sample_rep s)
    {
      switch(Self::s_extender_mode)
	{
#ifdef IS_SAMPLE_MOLECULE
	case EXTENDER_ATOMIC        : return this->get_moveset_atomic(landscape, parameters, s); break;
#endif
	case EXTENDER_GLOBAL        : return this->get_moveset_global(landscape, parameters, s); break;
	case EXTENDER_INTERPOLATION : return this->get_moveset_interpolation(landscape, parameters, s); break;
	default                     : assert(false);
	}
    }

  }//end namespace Models

}//end namespace SBL

#endif
