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

#ifndef _EXPLORATION_ALGORITHM_BASINS_HOPPING_WITH_ENERGY_FILTER_HPP_
#define _EXPLORATION_ALGORITHM_BASINS_HOPPING_WITH_ENERGY_FILTER_HPP_

/**
\file Exploration_algorithm_basins_hopping_with_energy_filter.hpp

   \brief Model of exploration algorithm for basins hopping enriched with energy filters.

   \author Frederic Cazals and Tom Dreyfus and Christine Roth

*/

#ifndef _EXPLORATION_ALGORITHM_BASINS_HOPPING_HPP_
#include "Exploration_algorithm_basins_hopping.hpp"
#endif

#ifndef _SBL_MODELS_CONFORMATION_TRAITS_HPP_
#include <SBL/Models/Conformation_traits.hpp>
#endif


//List of classes
template <class ELSampleType, class SampleRandomGenerator, class IsLowerSample>
class T_Sample_selector_for_BH_with_energy_filter;
template <class ELSampleType, class Quencher>
class T_Sample_extender_for_BH_with_energy_filter;

/**
   \sbl_add_package_internal_class{Landscape_explorer,

   \class T_Sample_selector_for_BH_with_energy_filter

   \brief Model of selector engine for BH using energy filters.

   \details While the base selector of basins hopping never checks if
   a conformation already exists (see class
   T_Sample_selector_for_BH)\, this selector implements a filter on
   energies for checking the existence of conformations. It uses a set
   for sorting the conformations of the algorithm database w.r.t their
   energy. Then\, conformations with similar energies are compared
   using the predicate provided by the parameters class. 

   \tparam ELSampleType Representation of an elevated conformation (has to define a method get_point returning its representation as a D-dimensional point).

   \tparam SampleRandomGenerator Functor building a new random conformation .

   \tparam IsLowerSample Predicate comparing two conformations w.r.t their energy (used for checking if a conformation already exists)
   }
*/
template <class ELSampleType, class SampleRandomGenerator, class IsLowerSample>
class T_Sample_selector_for_BH_with_energy_filter : public T_Sample_selector_for_BH<ELSampleType, SampleRandomGenerator>
{
public:
  
  typedef T_Sample_selector_for_BH_with_energy_filter<ELSampleType, SampleRandomGenerator, IsLowerSample> Self;
  
  typedef T_Sample_selector_for_BH<ELSampleType, SampleRandomGenerator>                                   Base;

  typedef ELSampleType                                     EL_sample_type;

  typedef SBL::Models::T_Conformation_traits<ELSampleType>                                     Conformation_traits;
  typedef typename Conformation_traits::FT                                                     FT;
  
private:

  std::multiset<EL_sample_type*, IsLowerSample>   m_samples;
  
public:
    
  template <class ExplorationAlgorithm>
  void update(ExplorationAlgorithm& explorer, typename ExplorationAlgorithm::EL_sample_rep s)
  {
    Base::update(explorer, s);
    this->m_samples.insert(explorer.get_sample(s));
  }
    
  void add_options(boost::program_options::options_description& options)const
  {
    Base::add_options(options);
  }
  
  bool check_options(std::string& message)const
  {
    return Base::check_options(message);
  }
  
  std::string get_output_prefix(void)const
  {
    return Base::get_output_prefix();
  }
  
  template <class ExplorationAlgorithm, class ExplorationParameters>
  typename ExplorationAlgorithm::EL_sample_rep operator()(ExplorationAlgorithm& explorer, ExplorationParameters& parameters)
  {
    return Base::operator()(explorer, parameters);
  }

  inline ELSampleType* get_last_generated_sample(void)
  {
    return Base::get_last_generated_sample();
  }    
  
  template <class ExplorationParameters>
  inline bool is_existing(ExplorationParameters& parameters, ELSampleType* s)
  {
    if(Base::is_existing(parameters, s))
      return true;
    
    std::pair< typename std::multiset<EL_sample_type*, IsLowerSample>::const_iterator,
	       typename std::multiset<EL_sample_type*, IsLowerSample>::const_iterator>
      equal_range = this->m_samples.equal_range(s);
    for(typename std::multiset<EL_sample_type*, IsLowerSample>::iterator it = equal_range.first; it != equal_range.second; it++)
      if(parameters.are_identical(s, *it))
	return true;
    return false;
  }
};


/**
   \sbl_add_package_internal_class{Landscape_explorer,

   \class T_Sample_extender_for_BH_with_energy_filter

   \brief Model of extender engine for BH using the energy filter of the selector.

   \details Its only difference with the class T_Sample_extender_for_BH\, is that the existence of the quenched extension is checked rather than compared to the selection.

   \tparam ELSampleType Representation of an elevated conformation (has to define a method get_point returning its representation as a D-dimensional point).

   \tparam Quencher Minimizer functor finding the quenched conformations -- see \sbl_ref_package{Real_value_function_minimizer} .
   }
*/
template <class ELSampleType, class Quencher>
class T_Sample_extender_for_BH_with_energy_filter
{
public:
  
  typedef T_Sample_extender_for_BH_with_energy_filter<ELSampleType, Quencher> Self;

  typedef ELSampleType                                     EL_sample_type;

  typedef SBL::Models::T_Conformation_traits<ELSampleType>                                     Conformation_traits;
  typedef typename Conformation_traits::FT                                                     FT;
  
private:

  Quencher              m_quencher;

  unsigned              m_nb_attempts;

  unsigned              m_nb_fails_delta;

  static unsigned       s_adaptive_displace_delta;

  static FT             s_target_proba_displace_delta;
  
public:
  
  inline T_Sample_extender_for_BH_with_energy_filter(void)
    : m_nb_attempts(0),
      m_nb_fails_delta(0)
  {
  }
    
  void add_options(boost::program_options::options_description& options)const
  {
    options.add_options()
      ("adaptive-displace-delta", boost::program_options::value<unsigned>(&Self::s_adaptive_displace_delta)->default_value(5), "Adapt the step size each N fails to extend (default is 5).")
      ("target-proba-dispalce-delta", boost::program_options::value<FT>(&Self::s_target_proba_displace_delta)->default_value(0.8, "0.8"), "Probability to change the step size each N fails to extend.");
  }
  
  bool check_options(std::string& message)const
  {
    std::ostringstream oss;
    if(Self::s_target_proba_displace_delta < 0 || Self::s_target_proba_displace_delta > 1)
      {
	oss << "Error: probability of changing step size should be in [0, 1] but is set to " << Self::s_target_proba_displace_delta << " !";
	message = oss.str();
	return false;
      }
    
    return true;
  }
  
  std::string get_output_prefix(void)const
  {
    std::ostringstream oss;
    
    if(Self::s_adaptive_displace_delta > 0)
      oss << "_displace_delta_" << Self::s_adaptive_displace_delta << "_";
    if(Self::s_target_proba_displace_delta != 0.8)
      oss << "_target_proba_displace_delta_" << Self::s_target_proba_displace_delta << "_";

    std::string prefix = oss.str();
    while(prefix.find_first_of('.') != std::string::npos)
      prefix.replace(prefix.find_first_of('.'), 1, "dot");
    
    return prefix;
  }
  
  template <class ExplorationAlgorithm, class ExplorationParameters, class Moveset>
  typename ExplorationAlgorithm::EL_sample_type* operator()(ExplorationAlgorithm& explorer, ExplorationParameters& parameters, Moveset& moveset)
  {
    std::pair<bool, EL_sample_type*> q;
    q.first = false;
                           
    while(!q.first)
      {
	EL_sample_type* e = moveset(parameters.get_displace_delta(explorer), *explorer.get_sample(explorer.get_selection()));
	q = this->m_quencher(e);

	this->m_nb_attempts++;

	if(!q.first)
	  continue;

	//Instead of checking identity with the selection, we look for any possible existing sample already recorded.
	if(explorer.get_selector().is_existing(parameters, q.second))
	  {
	    q.first = false;
	    delete q.second;
	    this->m_nb_fails_delta++;
	    parameters.set_displace_delta(explorer, this->get_new_displace_delta(explorer, parameters));
	  }

      }
    
    return q.second;
  }

private:

  template <class ExplorationAlgorithm, class ExplorationParameters>
  inline FT get_new_displace_delta(ExplorationAlgorithm& explorer, ExplorationParameters& parameters)
  {
    if(this->m_nb_attempts % Self::s_adaptive_displace_delta == 0)
      {
	FT proba = 1 - (double)this->m_nb_fails_delta / (double) this->m_nb_attempts;
	if(proba < Self::s_target_proba_displace_delta)
	  return parameters.get_displace_delta(explorer) / parameters.get_lambda_D(explorer);
	else
	  return parameters.get_displace_delta(explorer) * parameters.get_lambda_D(explorer);
      }
    return parameters.get_displace_delta(explorer);
  }

};//end class T_Sample_extender_for_BH_with_energy_filter

template <class ELSampleType, class Quencher>
unsigned
T_Sample_extender_for_BH_with_energy_filter<ELSampleType, Quencher>::s_adaptive_displace_delta = 5;
    
template <class ELSampleType, class Quencher>
typename T_Sample_extender_for_BH_with_energy_filter<ELSampleType, Quencher>::FT
T_Sample_extender_for_BH_with_energy_filter<ELSampleType, Quencher>::s_target_proba_displace_delta = 0.8;

#endif
