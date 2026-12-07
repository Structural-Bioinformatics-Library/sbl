// Copyright (C) 2008-2014 Inria Sophia Antipolis - Méditerranée (France).
// All rights reserved.
//
// This file Is Part Of the STRUCTURAL BIOINFORMATICS LIBRARY (SBL, see http://sbl.inria.fr).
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

#ifndef _STOP_CRITERION_MODULE_HPP_
#define _STOP_CRITERION_MODULE_HPP_


/**
   \file Stop_criterion_module.hpp

   \brief Module for checking if the explorer algorithm should stop.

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

#ifndef _BOOST_FILESYSTEM_HPP_
#define _BOOST_FILESYSTEM_HPP_
#include <boost/filesystem.hpp>
#endif

#ifndef _BOOST_ARCHIVE_XML_OARCHIVE_HPP_
#define _BOOST_ARCHIVE_XML_OARCHIVE_HPP_
#include <boost/archive/xml_oarchive.hpp>
#endif

#ifndef _STL_LIMITS_
#define _STL_LIMITS_
#include <limits>
#endif

#ifndef _STL_FSTREAM_
#define _STL_FSTREAM_
#include <fstream>
#endif

#ifndef _STL_IOSTREAM_
#define _STL_IOSTREAM_
#include <iostream>
#endif

#ifndef _STL_SET_
#define _STL_SET_
#include <set>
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
    class T_Stop_criterion_module;

    enum Stop_criterion_mode : unsigned
      {
	STOP_CRITERION_NUMBER_OF_SAMPLES,
	STOP_CRITERION_LANDMARKS,
	STOP_CRITERION_LANDMARKS_QUENCHED,
	STOP_CRITERION_CONNECTED
      };
  }

}

namespace std
{
  inline std::istream& operator>>(std::istream& in, SBL::Modules::Stop_criterion_mode& stop_mode)
  {
    std::string s;
    in >> s;
    if(s.compare("nb-samples") == 0)
      stop_mode = SBL::Modules::STOP_CRITERION_NUMBER_OF_SAMPLES;
    else if(s.compare("landmarks") == 0)
      stop_mode = SBL::Modules::STOP_CRITERION_LANDMARKS;
    else if(s.compare("quenched-to-landmarks") == 0)
      stop_mode = SBL::Modules::STOP_CRITERION_LANDMARKS_QUENCHED;
    else if(s.compare("connected") == 0)
      stop_mode = SBL::Modules::STOP_CRITERION_CONNECTED;
    else
      {
        assert(false);
      }
    return in;
  }
  inline std::ostream& operator<<(std::ostream& out, const SBL::Modules::Stop_criterion_mode& stop_mode)
  {
    switch(stop_mode)
      {
      case SBL::Modules::STOP_CRITERION_NUMBER_OF_SAMPLES : out << "nb-samples"; break;
      case SBL::Modules::STOP_CRITERION_LANDMARKS : out << "landmarks"; break;
      case SBL::Modules::STOP_CRITERION_LANDMARKS_QUENCHED : out << "quenched-to-landmarks"; break;
      case SBL::Modules::STOP_CRITERION_CONNECTED : out << "connected"; break;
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

       \class T_Stop_criterion_module

       \brief Module for checking if the explorer algorithm should stop.

       \details Module for checking if the explorer algorithm should stop.

       \tparam ModuleTraits Traits class defining the types Exploration_parameters\, Exploration_algorithm\, Quencher\, Is_lower_sample\, EL_sample_type and FT.
       }
    */
    template <class ModuleTraits>
    class T_Stop_criterion_module : public SBL::Modules::Module_base
    {

      //Types

    public:

      typedef T_Stop_criterion_module<ModuleTraits>                    Self;
      
      typedef SBL::Modules::Module_base                                Base;
       
      typedef typename ModuleTraits::Exploration_algorithm             Exploration_algorithm;
      
      typedef typename ModuleTraits::Exploration_parameters            Exploration_parameters;
      
      typedef typename ModuleTraits::Quencher                          Quencher;

      typedef typename Exploration_algorithm::EL_sample_rep            EL_sample_rep;
      
      typedef typename ModuleTraits::FT                                FT;

      typedef typename ModuleTraits::EL_sample_type                    EL_sample_type;
      
      typedef SBL::CSB::T_Conformation_traits<EL_sample_type>           Conformation_traits;
            
      typedef typename ModuleTraits::Is_lower_sample                   Is_lower_sample;

      typedef std::set<EL_sample_type*, Is_lower_sample>               EL_sample_set;

      //Attributes
      //! \name Attributes
      //! @{
    private:

      //Parameters

      //Mode for stoping the exploration.
      static Stop_criterion_mode s_stop_mode;

      //If by number of samples, number of samples when the exploration stop.
      static unsigned            s_nb_samples;

      //If by number of samples, number of samples when the exploration stop.
      static std::string         s_landmarks_filename;

      EL_sample_set              m_landmarks;

      bool                       m_landmarks_loaded;

      unsigned                   m_nb_visited_landmarks;

      //Input
      
      Exploration_algorithm* m_explorer;

      Exploration_parameters*    m_parameters;

      //Output

      bool                        m_has_to_stop;

      //Internal

      bool                        m_report_at_end;
      
      bool                        m_is_first_print;

      Quencher                    m_quencher;

      unsigned                    m_last_nb_samples;
      
    public:

      inline T_Stop_criterion_module(void);

      inline T_Stop_criterion_module(const Self& other);

      inline ~T_Stop_criterion_module(void);
      

      //! @}
      //! \name Accessors 
      //! @{

    public:

      inline void set_report_at_end(bool b);
      
      inline Exploration_algorithm*& get_exploration_algorithm(void);

      inline Exploration_parameters*& get_exploration_parameters(void);

      inline bool has_to_stop(void)const;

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

      //! @}                                                                                                                     
      //! \name Internal
      //! @{                     

    private:

      inline void load_landmarks(void);

      inline void erase_landmark(EL_sample_type* s);

      inline bool is_stoping_by_nb_samples(void);

      inline bool is_stoping_by_landmarks(void);

      inline bool is_stoping_by_landmarks_quenched(void);

      inline bool is_stoping_by_connected(void);

      //! @}

    };//end class T_Stop_criterion_module

    //Immplementation

    template <class ModuleTraits>
    SBL::Modules::Stop_criterion_mode 
    T_Stop_criterion_module<ModuleTraits>::s_stop_mode = STOP_CRITERION_NUMBER_OF_SAMPLES;
                                                         
    template <class ModuleTraits>
    unsigned
    T_Stop_criterion_module<ModuleTraits>::s_nb_samples = 100;

    template <class ModuleTraits>
    std::string
    T_Stop_criterion_module<ModuleTraits>::s_landmarks_filename = "";

    template <class ModuleTraits>
    T_Stop_criterion_module<ModuleTraits>::T_Stop_criterion_module(void)
	: Base(),
	  m_landmarks(),
	  m_landmarks_loaded(false),
	  m_nb_visited_landmarks(0),
	  m_explorer(NULL),
	  m_parameters(NULL),
	  m_has_to_stop(false),
	  m_report_at_end(false),
	  m_is_first_print(true),
	  m_last_nb_samples(0)
      {
      }

    template <class ModuleTraits>
    T_Stop_criterion_module<ModuleTraits>::T_Stop_criterion_module(const Self& other)
      : Base(other),
	m_landmarks(),
	m_landmarks_loaded(false),
	m_nb_visited_landmarks(0),
	m_explorer(other.m_explorer),
	m_parameters(other.m_parameters),
	m_has_to_stop(false),
	m_report_at_end(false),
	m_is_first_print(true),
	m_last_nb_samples(0)
    {
    }      

    template <class ModuleTraits>
    T_Stop_criterion_module<ModuleTraits>::~T_Stop_criterion_module(void)
    {
      for(EL_sample_type* s : this->m_landmarks)
	delete s;
    }

    template <class ModuleTraits>
    void
    T_Stop_criterion_module<ModuleTraits>::
    set_report_at_end(bool b)
    {
      this->m_report_at_end = b;
    }                     

    template <class ModuleTraits>
    typename T_Stop_criterion_module<ModuleTraits>::Exploration_algorithm*&
    T_Stop_criterion_module<ModuleTraits>::
    get_exploration_algorithm(void)
    {
      return this->m_explorer;
    }
    template <class ModuleTraits>
    typename T_Stop_criterion_module<ModuleTraits>::Exploration_parameters*&
    T_Stop_criterion_module<ModuleTraits>::
    get_exploration_parameters(void)
    {
      return this->m_parameters;
    }
    template <class ModuleTraits>
    bool
    T_Stop_criterion_module<ModuleTraits>::
    has_to_stop(void)const
    {
      return this->m_has_to_stop;
    }

    template <class ModuleTraits>
    void
    T_Stop_criterion_module<ModuleTraits>::
    run(unsigned verbose, std::ostream& out)
    {
      switch(Self::s_stop_mode)
	{
	case STOP_CRITERION_NUMBER_OF_SAMPLES : this->m_has_to_stop = this->is_stoping_by_nb_samples(); break;
        case STOP_CRITERION_LANDMARKS : this->m_has_to_stop = this->is_stoping_by_landmarks(); break;
        case STOP_CRITERION_LANDMARKS_QUENCHED : this->m_has_to_stop = this->is_stoping_by_landmarks_quenched(); break;	
        case STOP_CRITERION_CONNECTED : this->m_has_to_stop = this->is_stoping_by_connected(); break;
	default: assert(false);
	}
      
      if(verbose == 1)
	{
	  std::ostringstream oss;
	  switch(Self::s_stop_mode)
	    {
	    case STOP_CRITERION_NUMBER_OF_SAMPLES : oss << (Self::s_nb_samples - this->m_explorer->get_number_of_samples()) << " remaining samples"; break;
	    case STOP_CRITERION_LANDMARKS : oss << (this->m_landmarks.size()) << " remaining landmarks"; break;
	    case STOP_CRITERION_LANDMARKS_QUENCHED :  oss << (this->m_landmarks.size()) << " remaining landmarks"; break;  
	    case STOP_CRITERION_CONNECTED : oss << (this->m_explorer->get_number_of_connected_components()) << " connected components"; break;
	    default: assert(false);
	    }
	  if(&out == &std::cout)
	    {
	      if(this->m_is_first_print)
		{
		  out << "#samples | last energy | temperature | displace delta | stop criterion :" << std::endl;
		  this->m_is_first_print = false;
		}
	      out << "\33[2K\r#" << this->m_explorer->get_number_of_samples();
	      out << " | E: " << Conformation_traits::get_height(*this->m_explorer->get_sample(this->m_explorer->get_last_sample()));
	      out << " | T: " << this->m_parameters->get_temperature(this->m_explorer)
		  << " | D: " << this->m_parameters->get_displace_delta(this->m_explorer)
		  << " | " << oss.str()
		  << std::flush;
	    }
	  else
	    {
	      out << "#samples: " << this->m_explorer->get_number_of_samples();
	      if(this->m_explorer->get_number_of_samples() > 0)
		out << ", last energy: " << Conformation_traits::get_height(*this->m_explorer->get_sample(this->m_explorer->get_last_sample()));
	      out << ", temperature: " << this->m_parameters->get_temperature(this->m_explorer)
		  << ", displace delta: " << this->m_parameters->get_displace_delta(this->m_explorer)
		  << ", " << oss.str()
		  << std::endl;
	    }
	}

    }

    template <class ModuleTraits>
    void
    T_Stop_criterion_module<ModuleTraits>::
    statistics(std::ostream& out)
    {
      switch(Self::s_stop_mode)
	{
	case SBL::Modules::STOP_CRITERION_NUMBER_OF_SAMPLES : out << "Number of recorded samples: " << this->m_explorer->get_number_of_samples() << " / " << Self::s_nb_samples << std::endl; break;
	case SBL::Modules::STOP_CRITERION_CONNECTED         : out << "Number of connected components: " << this->m_explorer->get_number_of_connected_components() << std::endl; break;
	default                                             : out << "Number of remaining landmarks: " << this->m_landmarks.size() << std::endl; break;
	}
      
    }

    template <class ModuleTraits>
    std::string
    T_Stop_criterion_module<ModuleTraits>::
    get_name(void)const
    {
      return "Landscape_explorer";
    }

    template <class ModuleTraits>
    boost::program_options::options_description
    T_Stop_criterion_module<ModuleTraits>::
    add_options(void)
    {
      boost::program_options::options_description options("Stop Criterion");

      options.add_options()
	("stop-mode", boost::program_options::value<Stop_criterion_mode>(&Self::s_stop_mode)->default_value(STOP_CRITERION_NUMBER_OF_SAMPLES), "Stop mode:\n   -- nb-samples\n   -- landmarks\n   -- quenched-to-landmarks\n   -- connected")
        ("nb-samples", boost::program_options::value<unsigned>(&Self::s_nb_samples)->default_value(100), "If the mode is set, number of samples for stoping the algorithm.")
        ("landmarks", boost::program_options::value<std::string>(&Self::s_landmarks_filename), "If the mode is set, file listing the landmarks to visit before stoping the algorithm.");

      return options;
    }

    template <class ModuleTraits>
    bool
    T_Stop_criterion_module<ModuleTraits>::
    check_options(std::string& message)const
    {
      if(Self::s_stop_mode != STOP_CRITERION_NUMBER_OF_SAMPLES && Self::s_nb_samples != 100)
	{
	  message = "Error: cannot set the number of samples for stopping while criterion is not by number of samples !";
	  return false;
	}
      if(Self::s_stop_mode != STOP_CRITERION_NUMBER_OF_SAMPLES && Self::s_stop_mode != STOP_CRITERION_CONNECTED &&
	 Self::s_landmarks_filename.compare("") == 0)
	{
	  message = "Error: when stopping with landmarks, input filename is mandatory !";
	  return false;
	}
      if((Self::s_stop_mode == STOP_CRITERION_NUMBER_OF_SAMPLES || Self::s_stop_mode == STOP_CRITERION_CONNECTED) &&
	 Self::s_landmarks_filename.compare("") != 0)
	{
	  message = "Error: input filename is required only when stopping using landmarks !";
	  return false;
	}

      if(Self::s_stop_mode != STOP_CRITERION_NUMBER_OF_SAMPLES && Self::s_stop_mode != STOP_CRITERION_CONNECTED)
	{
	  std::ifstream in(Self::s_landmarks_filename.c_str());
	  if(!in.is_open())
	    {
	      std::ostringstream oss;
	      oss << "Error: cannot read landmarks filename : " << Self::s_landmarks_filename;
	      message = oss.str();
	      return false;
	    }
	  in.close();
	}
      return true;
    }
    
    template <class ModuleTraits>
    std::string
    T_Stop_criterion_module<ModuleTraits>::
    get_output_prefix(void)const
    {
      std::ostringstream oss;
      if(Self::s_stop_mode != SBL::Modules::STOP_CRITERION_NUMBER_OF_SAMPLES)
	oss << "_smode_" << Self::s_stop_mode << "_";
      switch(Self::s_stop_mode)
	{
	case SBL::Modules::STOP_CRITERION_NUMBER_OF_SAMPLES : oss << "_nb_samples_" << Self::s_nb_samples << "_"; break;
	case SBL::Modules::STOP_CRITERION_CONNECTED         : break;
	default                                             : oss << "_landmarks_" << boost::filesystem::path(Self::s_landmarks_filename).stem().string() << "_"; break; 
	}
      
      return oss.str();
    }

    template <class ModuleTraits>
    void
    T_Stop_criterion_module<ModuleTraits>::
    report(const std::string& prefix)
    {
      if(this->m_report_at_end)
	{
	  std::ofstream out_parameters((prefix + "_parameters.xml").c_str());
	  {
	    boost::archive::xml_oarchive ar(out_parameters);
	    ar & boost::serialization::make_nvp("parameters",*this->m_parameters);
	  }
	  out_parameters.close();
	}
    }

    
    template <class ModuleTraits>
    bool
    T_Stop_criterion_module<ModuleTraits>::
    is_runnable(void)const
    {
      return true;
    }

    template <class ModuleTraits>
    void
    T_Stop_criterion_module<ModuleTraits>::
    load_landmarks(void)
    {
      // Loaded once: the set empties as the landmarks are visited.
      // One landmark per line, read as the initial samples; its height is that of the sample.
      this->m_landmarks_loaded = true;
      std::ifstream in(Self::s_landmarks_filename.c_str());
      if(!in.is_open())
	{
	  std::cerr << "Error: cannot open the landmarks file " << Self::s_landmarks_filename << std::endl;
	  return;
	}
      std::size_t n = 0;
      while(true)
	{
	  EL_sample_type* s = new EL_sample_type();
	  if(!(in >> *s))
	    {
	      delete s;
	      break;
	    }
	  n++;
	  // Landmarks at the same height (up to the height epsilon) are the same landmark
	  if(!this->m_landmarks.insert(s).second)
	    delete s;
	}
      if(!in.eof())
	std::cerr << "Error: " << Self::s_landmarks_filename << ": landmark " << (n + 1) << " cannot be read; " << n << " landmarks loaded" << std::endl;
      in.close();
    }

    template <class ModuleTraits>
    void
    T_Stop_criterion_module<ModuleTraits>::
    erase_landmark(EL_sample_type* s)
    {
      typename EL_sample_set::iterator it = this->m_landmarks.find(s);
      if(it != this->m_landmarks.end())
	{
	  delete *it;
	  this->m_landmarks.erase(it);
	  this->m_nb_visited_landmarks++;
	}
    }

    template <class ModuleTraits>
    bool
    T_Stop_criterion_module<ModuleTraits>::
    is_stoping_by_nb_samples(void)
    {
      return this->m_explorer->get_number_of_samples() > Self::s_nb_samples;
    }

    template <class ModuleTraits>
    bool
    T_Stop_criterion_module<ModuleTraits>::
    is_stoping_by_landmarks(void)
    {
      if(!this->m_landmarks_loaded)
	this->load_landmarks();
      EL_sample_type* s = this->m_explorer->get_sample(this->m_explorer->get_last_sample());
      this->erase_landmark(s);
      return this->m_landmarks.empty();
    }

    template <class ModuleTraits>
    bool
    T_Stop_criterion_module<ModuleTraits>::
    is_stoping_by_landmarks_quenched(void)
    {
      if(!this->m_landmarks_loaded)
	this->load_landmarks();
      std::pair<bool, EL_sample_type*> s(this->m_quencher(this->m_explorer->get_sample(this->m_explorer->get_last_sample())));
      if(s.first)
	{
	  this->erase_landmark(s.second);
	  delete s.second;
	}
      return this->m_landmarks.empty();
    }

    template <class ModuleTraits>
    bool
    T_Stop_criterion_module<ModuleTraits>::
    is_stoping_by_connected(void)
    {
      //only use when multi-init, otherwise it is always connected
      return this->m_explorer->get_number_of_connected_components() == 1;
    }


  }//end namespace Modules

}//end namespace SBL

#endif
