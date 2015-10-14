#ifndef _EXPLORATION_ALGORITHM_BASINS_HOPPING_WITH_ENERGY_FILTER_HPP_
#define _EXPLORATION_ALGORITHM_BASINS_HOPPING_WITH_ENERGY_FILTER_HPP_

#ifndef _EXPLORATION_ALGORITHM_BASINS_HOPPING_HPP_
#include "Exploration_algorithm_basins_hopping.hpp"
#endif

//List of classes
template <class ELSampleType, class SampleRandomGenerator, class IsLowerSample>
class T_Sample_selector_for_BH_with_energy_filter;
template <class ELSampleType, class Quencher>
class T_Sample_extender_for_BH_with_energy_filter;


template <class ELSampleType, class SampleRandomGenerator, class IsLowerSample>
class T_Sample_selector_for_BH_with_energy_filter : public T_Sample_selector_for_BH<ELSampleType, SampleRandomGenerator>
{
public:
  
  typedef T_Sample_selector_for_BH_with_energy_filter<ELSampleType, SampleRandomGenerator, IsLowerSample> Self;
  
  typedef T_Sample_selector_for_BH<ELSampleType, SampleRandomGenerator>                                   Base;

  typedef ELSampleType                                     EL_sample_type;

  typedef typename EL_sample_type::FT                      FT;
  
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

template <class ELSampleType, class Quencher>
class T_Sample_extender_for_BH_with_energy_filter
{
public:
  
  typedef T_Sample_extender_for_BH_with_energy_filter<ELSampleType, Quencher> Self;

  typedef ELSampleType                                     EL_sample_type;

  typedef typename EL_sample_type::FT                      FT;
  
private:

  Quencher              m_quencher;

  unsigned              m_nb_attempts;

  unsigned              m_nb_fails_delta;

  static unsigned       s_adaptative_stepsize;

  static FT             s_target_proba_min;
  
public:
  
  inline T_Sample_extender_for_BH_with_energy_filter(void)
    : m_nb_attempts(0),
      m_nb_fails_delta(0)
  {
  }
    
  void add_options(boost::program_options::options_description& options)const
  {
    options.add_options()
      ("adaptative-stepsize", boost::program_options::value<unsigned>(&Self::s_adaptative_stepsize)->default_value(5), "Adapt the step size each N fails to extend (default is 5).")
      ("proba-stepsize", boost::program_options::value<FT>(&Self::s_target_proba_min)->default_value(0.8), "Probability to change the step size each N fails to extend.");
  }
  
  bool check_options(std::string& message)const
  {
    std::ostringstream oss;
    if(Self::s_target_proba_min < 0 || Self::s_target_proba_min > 1)
      {
	oss << "Error: probability of changing step size should be in [0, 1] but is set to " << Self::s_target_proba_min << " !";
	message = oss.str();
	return false;
      }
    
    return true;
  }
  
  std::string get_output_prefix(void)const
  {
    std::ostringstream oss;
    
    if(Self::s_adaptative_stepsize > 0)
      oss << "_stepsize_" << Self::s_adaptative_stepsize << "_";
    if(Self::s_target_proba_min != 0.8)
      oss << "_proba_stepsize_" << Self::s_target_proba_min << "_";

    std::string prefix = oss.str();
    while(prefix.find_first_of('.') != std::string::npos)
      prefix.replace(prefix.find_first_of('.'), 1, "_dot_");
    
    return prefix;
  }
  
  template <class ExplorationAlgorithm, class ExplorationParameters, class Moveset>
  typename ExplorationAlgorithm::EL_sample_type* operator()(ExplorationAlgorithm& explorer, ExplorationParameters& parameters, Moveset& moveset)
  {
    std::pair<bool, EL_sample_type*> q;
    q.first = false;
                           
    while(!q.first)
      {
	EL_sample_type* e = moveset(explorer, parameters, explorer.get_selection());
	q = this->m_quencher(e);

	this->m_nb_attempts++;
	      
	if(!q.first)
	  continue;

	q.second->set_height();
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
    if(this->m_nb_attempts % Self::s_adaptative_stepsize == 0)
      {
	FT proba = 1 - (double)this->m_nb_fails_delta / (double) this->m_nb_attempts;
	if(proba < Self::s_target_proba_min)
	  return parameters.get_displace_delta(explorer) / parameters.get_tau_Dmf(explorer);
	else
	  return parameters.get_displace_delta(explorer) * parameters.get_tau_Dmf(explorer);
      }
    return parameters.get_displace_delta(explorer);
  }
 
};//end class T_Sample_extender_for_BH

template <class ELSampleType, class Quencher>
unsigned
T_Sample_extender_for_BH_with_energy_filter<ELSampleType, Quencher>::s_adaptative_stepsize = 5;
    
template <class ELSampleType, class Quencher>
typename T_Sample_extender_for_BH_with_energy_filter<ELSampleType, Quencher>::FT
T_Sample_extender_for_BH_with_energy_filter<ELSampleType, Quencher>::s_target_proba_min = 0.8;

#endif
