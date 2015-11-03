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

#ifndef _BOOST_MATH_DISTRIBUTIONS_NORMAL_HPP_
#define _BOOST_MATH_DISTRIBUTIONS_NORMAL_HPP_
#include <boost/math/distributions/normal.hpp>
#endif

#ifndef _BOOST_DATE_TIME_POSIX_TIME_POSIX_TIME_HPP_
#define _BOOST_DATE_TIME_POSIX_TIME_POSIX_TIME_HPP_
#include <boost/date_time/posix_time/posix_time.hpp>
#endif

#ifndef _STL_LIMITS_
#define _STL_LIMITS_
#include <limits>
#endif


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
        EXTENDER_INTERPOLATION,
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
      if(s.compare("interpolation") == 0)
      extender_mode = SBL::Modules::EXTENDER_INTERPOLATION;
    else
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
      case SBL::Modules::EXTENDER_INTERPOLATION : out << "interpolation"; break;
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

      typedef typename EL_sample_type::FT                              FT;

      typedef boost::mt19937                                           RNG_type;
      
#ifdef IS_SAMPLE_MOLECULE
      class Moveset_atomic;
#endif
      class Moveset_global;

      class Moveset_interpolation;

      //Attributes

    private:


      //Input

      Exploration_parameters*    m_parameters;
      
      Exploration_algorithm* m_explorer;

      //Output

      EL_sample_type*                   m_extended_sample;

      //Internal

      Sample_extender*                  m_sample_extender;

      std::vector<EL_sample_type*>            m_extended_samples;

#ifdef IS_SAMPLE_MOLECULE
      Moveset_atomic                          m_moveset_atomic;
#endif
      
      Moveset_global                          m_moveset_global;

      Moveset_interpolation                   m_moveset_interpolation;

      //Parameters

      static Sample_extender_mode       s_extender_mode;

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

    private:

      inline EL_sample_type* get_moveset(void);

      //! @}

    };//end class T_Sample_extender_module

    //Immplementation
    
#ifdef IS_SAMPLE_MOLECULE
    template <class ModuleTraits>
    class T_Sample_extender_module<ModuleTraits>::Moveset_atomic
    {
    private:
      
      RNG_type                                m_rng;
      boost::uniform_real<>                   m_distribution_uniform;
      boost::variate_generator<RNG_type, boost::uniform_real<> > m_dice_uniform;
      
    public:

      Moveset_atomic(void)
	: m_rng(std::time(NULL)),
	  m_distribution_uniform(boost::uniform_real<>(0,1)),
	  m_dice_uniform(boost::variate_generator<RNG_type, boost::uniform_real<> >(this->m_rng, this->m_distribution_uniform))
      {
      }
      
      template <class ExplorationAlgorithm, class ExplorationParameters>
      inline EL_sample_type* operator()(ExplorationAlgorithm& explorer, ExplorationParameters& parameters, typename ExplorationAlgorithm::EL_sample_rep s)
      {
	std::vector<FT> coordinates;
	this->make_uniform_displace(parameters.get_displace_delta(explorer), explorer, s, std::back_inserter(coordinates));
	return new EL_sample_type(coordinates.size(), coordinates.begin() ,coordinates.end());
      }

    private:
      template <class ExplorationAlgorithm, class OutputIterator>
      inline OutputIterator make_uniform_displace(const FT& delta, ExplorationAlgorithm& explorer, typename ExplorationAlgorithm::EL_sample_rep s, OutputIterator out)
      {
	for(unsigned i = 0; i < explorer.get_sample(s)->dimension()/3; i++)
	  {
	    FT alpha = 2*CGAL_PI*this->m_dice_uniform();
	    FT r  = 2*this->m_dice_uniform() - 1;
	  
	    FT dx = delta*CGAL::sqrt(1 - r*r) * std::cos(alpha);
	    FT dy = delta*CGAL::sqrt(1 - r*r) * std::sin(alpha);
	    FT dz = delta*r;

	    *out = (*explorer.get_sample(s))[3*i  ] + dx;
	    *out = (*explorer.get_sample(s))[3*i+1] + dy;
	    *out = (*explorer.get_sample(s))[3*i+2] + dz;
	  }

	return out;
      }
    };
#endif

    template <class ModuleTraits>
    class T_Sample_extender_module<ModuleTraits>::Moveset_global
    {

    private:
      
      RNG_type                                m_rng;      
      boost::normal_distribution<>            m_distribution_normal;
      boost::variate_generator<RNG_type, boost::normal_distribution<> > m_dice_normal;
      
    public:

      Moveset_global(void)
	: m_rng(std::time(NULL)),
	  m_distribution_normal(),
	  m_dice_normal(boost::variate_generator<RNG_type, boost::normal_distribution<> >(this->m_rng, this->m_distribution_normal))
      {
      }
      
      template <class ExplorationAlgorithm, class ExplorationParameters>
      inline EL_sample_type* operator()(ExplorationAlgorithm& explorer, ExplorationParameters& parameters, typename ExplorationAlgorithm::EL_sample_rep s)
      {
	std::vector<FT> coordinates;
	this->make_uniform_displace_on_sphere(parameters.get_displace_delta(explorer), explorer, s, std::back_inserter(coordinates));
	return new EL_sample_type(coordinates.size(), coordinates.begin(), coordinates.end());
      }

    private:
 
      template <class ExplorationAlgorithm, class OutputIterator>
      inline OutputIterator make_uniform_displace_on_sphere(const FT& delta, ExplorationAlgorithm& explorer, typename ExplorationAlgorithm::EL_sample_rep s, OutputIterator out)
    {
      std::vector<FT> displaces;
      for(unsigned i = 0; i < explorer.get_sample(s)->dimension(); i++)
	displaces.push_back(this->m_dice_normal());

      FT squared_norm = 0;
      for(unsigned i = 0; i < explorer.get_sample(s)->dimension(); i++)
	squared_norm += displaces[i]*displaces[i];
      
      FT norm = CGAL::sqrt(squared_norm);

      for(unsigned i = 0; i < explorer.get_sample(s)->dimension(); i++)
	*out = (*explorer.get_sample(s))[i] + delta * displaces[i]/norm;
	
      return out;
    }
    };

    template <class ModuleTraits>
    class T_Sample_extender_module<ModuleTraits>::Moveset_interpolation
    {

    private:
      
      Distance                                m_distance;

      Moveset_global                          m_moveset_global;
            
    public:

      Moveset_interpolation(void)
	: m_distance(),
	  m_moveset_global()
      {
      }
      
      template <class ExplorationAlgorithm, class ExplorationParameters>
      inline EL_sample_type* operator()(ExplorationAlgorithm& explorer, ExplorationParameters& parameters, typename ExplorationAlgorithm::EL_sample_rep s)
      {
	//for the first iteration, there is no last generated sample,                                                                      
	//but it is not necessary since we can extend in any direction                                                                       
	//because we have only the initial point. We have to treat this                                                                      
	//special case.
	EL_sample_type* direction = explorer.get_last_generated_sample();
	if(direction == NULL)
	  return this->m_moveset_global(explorer, parameters, s);

	FT distance = this->m_distance(explorer.get_sample(s), direction);
	assert(distance > 0);
	typename CGAL::Cartesian_d<FT>::Vector_d v = (direction->get_point() - explorer.get_sample(s)->get_point())/ (distance / parameters.get_displace_delta(explorer));
	typename CGAL::Cartesian_d<FT>::Point_d  interpolated = explorer.get_sample(s)->get_point() + v;

	return new EL_sample_type(interpolated.dimension(), interpolated.cartesian_begin(), interpolated.cartesian_end());
      }
    };

    template <class ModuleTraits>
    Sample_extender_mode 
    T_Sample_extender_module<ModuleTraits>::s_extender_mode = EXTENDER_GLOBAL;

    template <class ModuleTraits>
    T_Sample_extender_module<ModuleTraits>::T_Sample_extender_module(void)
	: Base(),
	  m_parameters(NULL),
	  m_explorer(NULL),
	  m_sample_extender(NULL),
	  m_extended_sample(),
	  m_extended_samples()
	  
      {
      }

    template <class ModuleTraits>
    T_Sample_extender_module<ModuleTraits>::T_Sample_extender_module(const Self& other)
      : Base(other),
	m_parameters(other.m_parameters),
	m_explorer(other.m_explorer),
	m_sample_extender(NULL),
	m_extended_sample(NULL),
	m_extended_samples()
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
      out << "Height of extended sample: " << this->m_extended_sample->get_height() << std::endl;
      out << "Displace delta: " << this->m_parameters->get_displace_delta(*this->m_explorer) << std::endl;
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
      extend_mode_helper += "\n   -- interpolation";
      
      options.add_options()      
	("extender-mode", boost::program_options::value<Sample_extender_mode>(&Self::s_extender_mode)->default_value(EXTENDER_GLOBAL), extend_mode_helper.c_str());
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
      if(Self::s_extender_mode != EXTENDER_GLOBAL)
	oss << "_emode_" << Self::s_extender_mode << "_";

      std::string prefix = oss.str() + this->m_sample_extender->get_output_prefix();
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

    template <class ModuleTraits>
    typename T_Sample_extender_module<ModuleTraits>::EL_sample_type*
    T_Sample_extender_module<ModuleTraits>::
    get_moveset(void)
    {
      switch(Self::s_extender_mode)
	{
#ifdef IS_SAMPLE_MOLECULE
	case EXTENDER_ATOMIC        : return (*this->m_sample_extender)(*this->m_explorer, *this->m_parameters, this->m_moveset_atomic); break;
#endif
	case EXTENDER_GLOBAL        : return (*this->m_sample_extender)(*this->m_explorer, *this->m_parameters, this->m_moveset_global); break;
	case EXTENDER_INTERPOLATION : return (*this->m_sample_extender)(*this->m_explorer, *this->m_parameters, this->m_moveset_interpolation); break;
	default                     : assert(false);
	}
    }

  }//end namespace Modules

}//end namespace SBL

#endif
