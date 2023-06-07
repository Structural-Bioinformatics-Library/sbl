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
// Author(s)     : Frédéric Cazals <frederic.cazals@inria.fr>
//                 Tom Dreyfus <tom.dreyfus@inria.fr>
//                 Christine Roth <christine.roth@inria.fr>
//                
//

#ifndef _EXPLORATION_PARAMETERS_HPP_
#define _EXPLORATION_PARAMETERS_HPP_


/**
\file Distance_functions.hpp

   \brief Models for the non-contextual parameters used during the exploration algorithm.

   \author Frederic Cazals and Tom Dreyfus and Christine Roth

*/

#ifndef _SBL_IO_LOADER_BASE_HPP_
#include <SBL/IO/Loader_base.hpp>
#endif

#ifndef _CGAL_CARTESIAN_H_
#define _CGAL_CARTESIAN_H_
#include <CGAL/Cartesian.h>
#endif

#ifndef _BOSST_SERIALIZATION_NVP_HPP_
#define _BOSST_SERIALIZATION_NVP_HPP_
#include <boost/serialization/nvp.hpp>
#endif

#ifndef _BOSST_SERIALIZATION_LIST_HPP_
#define _BOSST_SERIALIZATION_LIST_HPP_
#include <boost/serialization/list.hpp>
#endif

#ifndef _SBL_MODELS_CONFORMATION_TRAITS_HPP_
#include <SBL/Models/Conformation_traits.hpp>
#endif

//List of classes
template <class FT, class Distance>
class T_Exploration_parameters_default;
template <class FT, class Distance>
class T_Exploration_parameters_with_layers;
template <class ExplorationParametersBase>
class T_Exploration_parameters_with_reinit;
template <class ExplorationParametersBase, class ELSampleRep>
class T_Exploration_parameters_with_memory;
template <class ExplorationParametersBase, class ELSampleType, class ELSampleRep>
class T_Exploration_parameters_with_sample_map;

/**
   \sbl_add_package_internal_class{Landscape_explorer,

   \class T_Exploration_parameters_default

   \brief Default representation of the parameters of the exploration algorithm

   \details 

   The default parameters are the temperature\, lambda_T\, the
   displace delta and lambda_D. There are also epsilon values on the
   energies and distances between conformations when checking if two
   conformations are similar. In order to initialize the parameters
   when starting the algorithm\, this class is a loader (see package
   \sbl_ref_package{Module_base})Only the temperature and the displace
   delta evolves during the algorithm: all values are stored in a list
   for possible analysis of temperature and displace delta evolution
   during the algorithm. Note that parameters can be updated after the
   selection\, after the extension or after the insertion. By
   default\, they are updated after the insertion. This does not
   prevent the algorithm to update part of the parameters for its own
   purpose.

   \tparam NumberType Output number type of the distance.

   \tparam Distance Distance functor between two conformations.
   }
*/
template <class NumberType, class Distance>
class T_Exploration_parameters_default : public SBL::IO::Loader_base
{

public:

  typedef NumberType                                            FT;

  typedef T_Exploration_parameters_default<FT, Distance> Self;

  typedef SBL::IO::Loader_base                                  Base;

      
  typedef SBL::Models::T_Conformation_traits<typename std::remove_pointer<typename Distance::Point>::type>                                     Conformation_traits;
  
  class Is_lower_sample
  {
  public:
    inline bool operator()(const typename Distance::Point& p, const typename Distance::Point& q)const
    {
      return Self::is_lower(p, q);
    }
  };
  
private:

  static FT     s_temperature_init;

  static FT     s_lambda_T;

  static FT     s_displace_delta_init;

  static FT     s_lambda_D;

  static FT     s_height_epsilon;

  static FT     s_distance_epsilon;

  static Distance s_distance;
  
  std::list<FT>   m_temperatures;

  std::list<FT>   m_displace_deltas;
  
public:

  inline boost::program_options::options_description add_options(void) override
  {
      boost::program_options::options_description options("Landscape Explorer Parameters");

      options.add_options()
	("temperature", boost::program_options::value<FT>(&Self::s_temperature_init)->default_value(2, "2"), "Initial temperature to start with.")
	("lambda-T", boost::program_options::value<FT>(&Self::s_lambda_T)->default_value(0.95, "0.95"), "Multiplicative factor for adjusting the temperature.")
	("displace-delta", boost::program_options::value<FT>(&Self::s_displace_delta_init)->default_value(0.2, "0.2"), "Radius of the sphere from which a sample is extended.")
	("lambda-D", boost::program_options::value<FT>(&Self::s_lambda_D)->default_value(0.95, "0.95"), "Multiplicative factor when changing the displace delta.")
	("height-epsilon", boost::program_options::value<FT>(&Self::s_height_epsilon)->default_value(0.001), "Epsilon value on the height under which two samples are considered to be identical.")
	("distance-epsilon", boost::program_options::value<FT>(&Self::s_distance_epsilon)->default_value(0, "0"), "Second epsilon value on the distance under which two samples are considered to be identical (if not positive, not used).");

      return options;
  }

  inline bool load(unsigned verbose, std::ostream& out) override
  {
    this->m_temperatures.push_back(Self::s_temperature_init);
    this->m_displace_deltas.push_back(Self::s_displace_delta_init);
    return true;
  }

  inline bool check_options(std::string& message) const override
  {
    std::ostringstream oss;
    if(Self::s_lambda_T <= 0 || Self::s_lambda_T > 1)
      {
	oss << "Error: lambda_T should be in (0, 1] but is " << Self::s_lambda_T << std::endl;
	return false;
      }
    if(Self::s_lambda_D <= 0 || Self::s_lambda_D > 1)
      {
	oss << "Error: lambda_D should be in (0, 1] but is set to " << Self::s_lambda_D << " !";
	message = oss.str();
	return false;
      }
    if(Self::s_displace_delta_init <= 0)
      {
	oss << "Error: displace delta should be strictely positive but is " << Self::s_displace_delta_init << std::endl;
	return false;
      }
    if(Self::s_height_epsilon <= 0)
      {
	oss << "Error: Epsilon value should be strictely positive but is set to " << Self::s_height_epsilon << " !";
	message = oss.str();
	return false;
      }
    return true;
  }

  inline std::string get_name(void) const override
  {
    return "Landscape_explorer";
  }

  inline std::string get_output_prefix(void) const override
  {
    std::ostringstream oss;
    oss << "_temp_" << Self::s_temperature_init << "_";
    if(Self::s_lambda_T != 0.95)
      oss << "_lambda_T_" << Self::s_lambda_T << "_";
    oss << "_delta_" << Self::s_displace_delta_init << "_";
    if(Self::s_lambda_D != 0.95)
      oss << "_lambda_D_" << Self::s_lambda_D << "_";
    oss << "_epsh_" << Self::s_height_epsilon << "_";
    if(Self::s_distance_epsilon > 0)
      oss << "_epsd_" << Self::s_distance_epsilon << "_";                
    std::string prefix = oss.str();
    while(prefix.find_first_of('.') != std::string::npos)
      prefix.replace(prefix.find_first_of('.'), 1, "dot");
    return prefix;
  }

  template <class ExplorationAlgorithm>
  inline void update_after_selection(ExplorationAlgorithm& explorer, typename ExplorationAlgorithm::EL_sample_rep s)
  {
    //no update
  }

  template <class ExplorationAlgorithm>
  inline void update_after_insertion(ExplorationAlgorithm& explorer, typename ExplorationAlgorithm::EL_sample_rep s)
  {
    explorer.get_selector().update(explorer, s);
  }

  template <class ExplorationAlgorithm>
  inline void update_after_tuning(ExplorationAlgorithm& explorer, typename ExplorationAlgorithm::EL_sample_rep s)
  {
    //no update
  }

  static inline bool is_lower(const typename Distance::Point& p, const typename Distance::Point& q)
  {
    return Conformation_traits::get_height(*p) + Self::s_height_epsilon < Conformation_traits::get_height(*q);
  }        

  static inline bool are_identical(const typename Distance::Point& p, const typename Distance::Point& q)
  {
    if(CGAL::abs(Conformation_traits::get_height(*q) - Conformation_traits::get_height(*p)) >= Self::s_height_epsilon)
      return false;

    if(Self::s_distance_epsilon <= 0)
      return true;
    else
      return Self::s_distance(p, q) < Self::s_distance_epsilon;
  }
  
  template <class ExplorationAlgorithm>
  inline const FT& get_initial_temperature(ExplorationAlgorithm& explorer)const
  {
    return Self::s_temperature_init;
  }
  template <class ExplorationAlgorithm>
  inline const FT& get_initial_displace_delta(ExplorationAlgorithm& explorer)const
  {
    return Self::s_displace_delta_init;
  }                               
  
  template <class ExplorationAlgorithm>
  inline const FT& get_temperature(ExplorationAlgorithm& explorer)const
  {
    return this->m_temperatures.back();
  }
  template <class ExplorationAlgorithm>
  inline void set_temperature(ExplorationAlgorithm& explorer, const FT& temperature)
  {
    if(this->m_temperatures.back() != temperature)
      this->m_temperatures.push_back(temperature);
  }
  template <class ExplorationAlgorithm>
  inline const FT& get_lambda_T(ExplorationAlgorithm& explorer)const
  {
    return Self::s_lambda_T;
  }
  template <class ExplorationAlgorithm>
  inline const FT& get_displace_delta(ExplorationAlgorithm& explorer)const
  {
    return this->m_displace_deltas.back();
  }
  template <class ExplorationAlgorithm>
  inline void set_displace_delta(ExplorationAlgorithm& explorer, const FT& displace_delta)
  {
    if(this->m_displace_deltas.back() != displace_delta)
      this->m_displace_deltas.push_back(displace_delta);
  }
  template <class ExplorationAlgorithm>
  inline const FT& get_lambda_D(ExplorationAlgorithm& explorer)const
  {
    return Self::s_lambda_D;
  }
  template <class ExplorationAlgorithm>
  inline const FT& get_epsilon_height(ExplorationAlgorithm& explorer)const
  {
    return Self::s_height_epsilon;
  }
  template <class ExplorationAlgorithm>
  inline const FT& get_epsilon_distance(ExplorationAlgorithm& explorer)const
  {
    return Self::s_distance_epsilon;
  }

  friend class boost::serialization::access;

  template <class Archive>
  inline void serialize(Archive& ar, const unsigned BOOST_PFTO int version)
  {
    ar & boost::serialization::make_nvp("temperatures", this->m_temperatures);
    ar & boost::serialization::make_nvp("displace_deltas", this->m_displace_deltas);  
  }                   
  
};//end class T_Exploration_parameters_default

//Implementation

template <class FT, class Distance>
FT T_Exploration_parameters_default<FT, Distance>::s_temperature_init = 2;

template <class FT, class Distance>
FT T_Exploration_parameters_default<FT, Distance>::s_lambda_T = 0.95;

template <class FT, class Distance>
FT T_Exploration_parameters_default<FT, Distance>::s_displace_delta_init = 0.2;
    
template <class FT, class Distance>
FT T_Exploration_parameters_default<FT, Distance>::s_lambda_D = 0.95;

template <class FT, class Distance>
FT T_Exploration_parameters_default<FT, Distance>::s_height_epsilon = 0.001;

template <class FT, class Distance>
FT T_Exploration_parameters_default<FT, Distance>::s_distance_epsilon = 0;

template <class FT, class Distance>
Distance T_Exploration_parameters_default<FT, Distance>::s_distance;

/**
   \sbl_add_package_internal_class{Landscape_explorer,

   \class T_Exploration_parameters_with_layers

   \brief Representation of the parameters of the exploration algorithm by layers

   \details It works as the class T_Exploration_parameters_default
   except that it is possible to initialize different layers of
   parameters\, each layer initializing its own temperature\, lambda_T\, displace delta and lambda_D. Each layer is defined by a
   (possibly infinite) interval of energy for which the parameters are
   adapted and make more sense for the algorithm.

   \tparam NumberType Output number type of the distance.

   \tparam Distance Distance functor between two conformations.
   }
*/
template <class NumberType, class Distance>
class T_Exploration_parameters_with_layers : public SBL::IO::Loader_base
{

public:

  typedef NumberType                                            FT;

  typedef T_Exploration_parameters_with_layers<FT, Distance> Self;

  typedef SBL::IO::Loader_base                                  Base;
      
  typedef SBL::Models::T_Conformation_traits<typename Distance::Point>                                     Conformation_traits;

    class Is_lower_sample
    {
    public:
      inline bool operator()(const typename Distance::Point& p, const typename Distance::Point& q)const
      {
	return Self::is_lower(p, q);
      }
    };

private:

  static unsigned            s_nb_layers;

  static std::vector<FT>     s_temperature_inits;

  static std::vector<FT>     s_displace_delta_inits;

  static std::vector<FT>     s_height_epsilons;

  static std::vector<FT>     s_distance_epsilons;

  static Distance s_distance;

  std::vector<FT>            m_temperatures;

  std::vector<FT>            m_displace_deltas;

public:

  inline boost::program_options::options_description add_options(void)const
  {
    boost::program_options::options_description options("Landscape Explorer Parameters");

    options.add_options()
      ("nb-layers", boost::program_options::value<unsigned>(&Self::s_nb_layers)->default_value(2), "Number of layers.")
      ("temperature", boost::program_options::value<std::vector<FT> >(&Self::s_temperature_inits), "Initial temperatures to start with.")
      ("displace-delta", boost::program_options::value<std::vector<FT> >(&Self::s_displace_delta_inits), "Radii of the sphere from which a sample is extended.")
      ("height-epsilon", boost::program_options::value<std::vector<FT> >(&Self::s_height_epsilons), "Epsilon values on the height under which two samples are considered to be identical.")
      ("distance-epsilon", boost::program_options::value<std::vector<FT> >(&Self::s_distance_epsilons), "Second epsilons value on the distance under which two samples are considered to be identical.");

    return options;
  }

  inline bool load(unsigned verbose, std::ostream& out)
  {
    FT init = Self::s_temperature_inits.back();
    while(Self::s_temperature_inits.size() < Self::s_nb_layers)
      Self::s_temperature_inits.push_back(init);
    init = Self::s_displace_delta_inits.back();
    while(Self::s_displace_delta_inits.size() < Self::s_nb_layers)
      Self::s_displace_delta_inits.push_back(init);
    init = Self::s_height_epsilons.back();
    while(Self::s_height_epsilons.size() < Self::s_nb_layers)
      Self::s_height_epsilons.push_back(init);
    init = Self::s_distance_epsilons.back();
    while(Self::s_distance_epsilons.size() < Self::s_nb_layers)
      Self::s_distance_epsilons.push_back(init);
    
    for(unsigned i = 0; i < Self::s_nb_layers; i++)
      {
	this->m_temperatures.push_back(Self::s_temperature_inits[i]);
	this->m_displace_deltas.push_back(Self::s_displace_delta_inits[i]);
      }
    return true;
  }

  inline bool check_options(std::string& message)const
  {
    std::ostringstream oss;

    if(Self::s_nb_layers < 2)
      {
	oss << "Error: at least 2 layers are required." << std::endl;
	return false;
      }           
    if(Self::s_temperature_inits.empty() || Self::s_temperature_inits.size() > Self::s_nb_layers)
      {
	oss << "Error: at least 1 but less than " << Self::s_nb_layers << " displace delta should be specified." << std::endl;
	return false;
      }               
    if(Self::s_displace_delta_inits.empty() || Self::s_displace_delta_inits.size() > Self::s_nb_layers)
      {
	oss << "Error: at least 1 but less than " << Self::s_nb_layers << " displace delta should be specified." << std::endl;
	return false;
      }
    if(Self::s_height_epsilons.empty() || Self::s_height_epsilons.size() > Self::s_nb_layers)
      {
	oss << "Error: at least 1 but less than " << Self::s_nb_layers << " displace delta should be specified." << std::endl;
	return false;
      }

    if(Self::s_distance_epsilons.empty() || Self::s_distance_epsilons.size() > Self::s_nb_layers)
      {
	oss << "Error: at least 1 but less than " << Self::s_nb_layers << " displace delta should be specified." << std::endl;
	return false;
      }
    
    for(unsigned i = 0; i < Self::s_displace_delta_inits.size(); i++)
      if(Self::s_displace_delta_inits[i] <= 0)
	{
	  oss << "Error: " << i << "th displace delta should be strictely positive but is " << Self::s_displace_delta_inits[i] << std::endl;
	  return false;
	}
    for(unsigned i = 0; i < Self::s_height_epsilons.size(); i++)
    if(Self::s_height_epsilons[i] <= 0)
      {
	oss << "Error: " << i << "th epsilon value should be strictely positive but is set to " << Self::s_height_epsilons[i] << " !";
        message = oss.str();
	return false;
      }
    return true;
  }

  inline std::string get_name(void)const
  {
    return "Landscape_explorer";
  }

  inline std::string get_output_prefix(void)const
  {
    std::ostringstream oss;
    for(unsigned i = 0; i < Self::s_temperature_inits.size(); i++)
      oss << "_temp_" << Self::s_temperature_inits[i] << "_";
    for(unsigned i = 0; i < Self::s_displace_delta_inits.size(); i++)
      oss << "_delta_" << Self::s_displace_delta_inits[i] << "_";
    for(unsigned i = 0; i < Self::s_height_epsilons.size(); i++)
      oss << "_epsh_" << Self::s_height_epsilons[i] << "_";
    for(unsigned i = 0; i < Self::s_distance_epsilons.size(); i++)
      if(Self::s_distance_epsilons[i] > 0)
	oss << "_epsd_" << Self::s_distance_epsilons[i] << "_";
    std::string prefix = oss.str();
    while(prefix.find_first_of('.') != std::string::npos)
      prefix.replace(prefix.find_first_of('.'), 1, "dot");
    return prefix;
  }

  template <class ExplorationAlgorithm>
  inline void update_after_selection(ExplorationAlgorithm& explorer, typename ExplorationAlgorithm::EL_sample_rep s)
  {
    //no update
  }

  template <class ExplorationAlgorithm>
  inline void update_after_insertion(ExplorationAlgorithm& explorer, typename ExplorationAlgorithm::EL_sample_rep s)
  {
    explorer.get_selector().update(explorer, s);
  }

  template <class ExplorationAlgorithm>
  inline void update_after_tuning(ExplorationAlgorithm& explorer, typename ExplorationAlgorithm::EL_sample_rep s)
  {
    //no update
  }
  static inline bool is_lower(const typename Distance::Point& p, const typename Distance::Point& q)
  {
    return Conformation_traits::get_height(*p) + Self::s_height_epsilons[0] < Conformation_traits::get_height(*q);
  }
  static inline bool are_identical(const typename Distance::Point& p, const typename Distance::Point& q)
  {    
    if(CGAL::abs(Conformation_traits::get_height(*q) - Conformation_traits::get_height(*p)) >= Self::s_height_epsilons[0])
      return false;

    if(Self::s_distance_epsilons[0] <= 0)
      return true;
    else
      return Self::s_distance(p, q) < Self::s_distance_epsilons[0];
  }

  template <class ExplorationAlgorithm>
  inline const FT& get_initial_temperature(ExplorationAlgorithm& explorer)const
  {
    return Self::s_temperature_inits[explorer.get_current_layer()];
  }
  template <class ExplorationAlgorithm>
  inline const FT& get_initial_displace_delta(ExplorationAlgorithm& explorer)const
  {
    return Self::s_displace_delta_inits[explorer.get_current_layer()];
  }
  template <class ExplorationAlgorithm>
  inline const FT& get_temperature(ExplorationAlgorithm& explorer)const
  {
    return this->m_temperatures[explorer.get_current_layer()];
  }
  template <class ExplorationAlgorithm>
  inline void set_temperature(ExplorationAlgorithm& explorer, const FT& temperature)
  {
    this->m_temperatures[explorer.get_current_layer()] = temperature;
  }
  template <class ExplorationAlgorithm>
  inline const FT& get_displace_delta(ExplorationAlgorithm& explorer)const
  {
    return this->m_displace_deltas[explorer.get_current_layer()];
  }
  template <class ExplorationAlgorithm>
  inline void set_displace_delta(ExplorationAlgorithm& explorer, const FT& displace_delta)
  {
    this->m_displace_deltas[explorer.get_current_layer()] = displace_delta;
  }
  template <class ExplorationAlgorithm>
  inline const FT& get_epsilon_height(ExplorationAlgorithm& explorer)const
  {
    return Self::s_height_epsilons[explorer.get_current_layer()];
  }
  template <class ExplorationAlgorithm>
  inline const FT& get_epsilon_distance(ExplorationAlgorithm& explorer)const
  {
    return Self::s_distance_epsilons[explorer.get_current_layer()];
  }

};//end class T_Exploration_parameters_with_layers

//Implementation

template <class FT, class Distance>
unsigned T_Exploration_parameters_with_layers<FT, Distance>::s_nb_layers;

template <class FT, class Distance>
std::vector<FT> T_Exploration_parameters_with_layers<FT, Distance>::s_temperature_inits;

template <class FT, class Distance>
std::vector<FT> T_Exploration_parameters_with_layers<FT, Distance>::s_displace_delta_inits;

template <class FT, class Distance>
std::vector<FT> T_Exploration_parameters_with_layers<FT, Distance>::s_height_epsilons;

template <class FT, class Distance>
std::vector<FT> T_Exploration_parameters_with_layers<FT, Distance>::s_distance_epsilons;

template <class FT, class Distance>
Distance T_Exploration_parameters_with_layers<FT, Distance>::s_distance;



/**
   \sbl_add_package_internal_class{Landscape_explorer,

   \class T_Exploration_parameters_with_reinit

   \brief Representation of the parameters with a reinitialization of
   temperature and displace delta in a fixed interval

   \details It uses a base parameters class and just updates the
   parameters after insertion of a sample in the database of the
   algorithm. If the number of samples in the database reaches a
   multiple of a given number of steps\, then all parameters are set
   to their initial value.

   \tparam ExplorationParametersBase Base class defining the base parameters and functionalities
   }
*/
template <class ExplorationParametersBase>
class T_Exploration_parameters_with_reinit : public ExplorationParametersBase
{

public:

  typedef T_Exploration_parameters_with_reinit<ExplorationParametersBase> Self;

  typedef ExplorationParametersBase     Base;
  
private:

  static unsigned s_reinit_number;

public:

  inline boost::program_options::options_description add_options(void) override
  {
    boost::program_options::options_description options = Base::add_options();

    options.add_options()
      ("reinit-number", boost::program_options::value<unsigned>(&Self::s_reinit_number)->default_value(0), "Reinitialize all the parameters to their initial value each N samples (0 means never).");

    return options;
  }

  inline std::string get_output_prefix(void) const override
  {
    std::string prefix = Base::get_output_prefix();
    std::ostringstream oss;
    if(Self::s_reinit_number > 0)
      oss << "_reinit_number_" << Self::s_reinit_number << "_";
    prefix += oss.str();
    while(prefix.find_first_of('.') != std::string::npos)
      prefix.replace(prefix.find_first_of('.'), 1, "dot");
    return prefix;
  }

  template <class ExplorationAlgorithm>
  inline void update_after_insertion(ExplorationAlgorithm& explorer, typename ExplorationAlgorithm::EL_sample_rep s)
  {
    Base::update_after_insertion(explorer, s);
    if(Self::s_reinit_number > 0 && explorer.get_number_of_samples() > 0 && explorer.get_number_of_samples() % Self::s_reinit_number == 0)
      {
	Base::set_temperature(explorer, Base::get_initial_temperature(explorer));
	Base::set_displace_delta(explorer, Base::get_initial_displace_delta(explorer));
      }
  }

};//end class T_Exploration_parameters_with_reinit

//Implementation

template <class ExplorationParametersBase>
unsigned T_Exploration_parameters_with_reinit<ExplorationParametersBase>::s_reinit_number = 0;

/**
   \sbl_add_package_internal_class{Landscape_explorer,

   \class T_Exploration_parameters_with_memory

   \brief Representation of the parameters with a map from the samples
   of the algorithm database to the value of the parameters when the corresponding sample was inserted.

   \details It uses a base parameters class and updates the parameters :

   \li after selection : the new parameters are the ones associated with the selected sample\,

   \li after acceptance test: when a sample is accepted\, the
   parameters of the selection that leads to the accepted sample are
   updated with the current parameters\,

   \li after insertion: when a sample is inserted in the algorithm
   database\, the value of the used parameters are associated to this
   sample.

   \tparam ExplorationParametersBase Base class defining the base parameters and functionalities
   }
*/
template <class ExplorationParametersBase, class ELSampleRep>
class T_Exploration_parameters_with_memory : public ExplorationParametersBase
{

public:

  typedef T_Exploration_parameters_with_memory<ExplorationParametersBase, ELSampleRep> Self;

  typedef ExplorationParametersBase                  Base;

  typedef std::map<ELSampleRep, typename Base::FT>                   Sample_to_value_map;
  
private:

  Sample_to_value_map m_temperature_map;

  Sample_to_value_map m_displace_delta_map;
  
public:

  template <class ExplorationAlgorithm>
  inline void update_after_selection(ExplorationAlgorithm& explorer, typename ExplorationAlgorithm::EL_sample_rep s)
  {
    Base::update_after_selection(explorer, s);
    Base::set_temperature(explorer, this->m_temperature_map[s]);
    Base::set_displace_delta(explorer, this->m_displace_delta_map[s]);
  }

  template <class ExplorationAlgorithm>
  inline void update_after_insertion(ExplorationAlgorithm& explorer, typename ExplorationAlgorithm::EL_sample_rep s)
  {
    Base::update_after_insertion(explorer, s);
    this->m_temperature_map.insert(std::make_pair(s, Base::get_temperature(explorer)));
    this->m_displace_delta_map.insert(std::make_pair(s, Base::get_displace_delta(explorer)));
  }

  template <class ExplorationAlgorithm>
  inline void update_after_tuning(ExplorationAlgorithm& explorer, typename ExplorationAlgorithm::EL_sample_rep s)
  {
    Base::update_after_tuning(explorer, s);
    this->m_temperature_map[s] = Base::get_temperature(explorer);
    this->m_displace_delta_map[s] = Base::get_displace_delta(explorer);
  }

};//end class T_Exploration_parameters_with_memory

/**
   \sbl_add_package_internal_class{Landscape_explorer,

   \class  T_Exploration_parameters_with_sample_map

   \brief Representation of the parameters with a map from the samples
   to their representation in the database of the algorithm.

   \details This is used for an easy access to a sample
   representation\, in particular when exploration algorithms are
   using spatial search. Spatial search engines deal with sample
   types\, allowing to search non recorded sample (i.e\, sample with no
   representation in the database) in the database. Thus\, when spatial
   search is used\, a map from a sample to its representation is
   mandatory. The map is updated each time a new sample is inserted in
   the database.

   \tparam ExplorationParametersBase Base class defining the base parameters and functionalities

   \tparam ELSampleType Data structure representing a conformation.

   \tparam ELSampleRep Representation of a sample in the database of the exploration algorithm.
   }
*/

template <class ExplorationParametersBase, class ELSampleType, class ELSampleRep>
class T_Exploration_parameters_with_sample_map : public ExplorationParametersBase
{

public:

  typedef T_Exploration_parameters_with_sample_map<ExplorationParametersBase, ELSampleType, ELSampleRep> Self;

  typedef ExplorationParametersBase Base;

  typedef std::map<ELSampleType*, ELSampleRep>                EL_sample_type_to_rep_map;

private:

  EL_sample_type_to_rep_map m_type_to_rep_map;
  
public:

  inline ELSampleRep get_sample_rep(ELSampleType* s)
  {
    return this->m_type_to_rep_map[s];
  }
  
  template <class ExplorationAlgorithm>
  inline void update_after_insertion(ExplorationAlgorithm& explorer, typename ExplorationAlgorithm::EL_sample_rep s)
  {
    Base::update_after_insertion(explorer, s);
    this->m_type_to_rep_map.insert(std::make_pair(explorer.get_sample(s), s));
  }

};

#endif
