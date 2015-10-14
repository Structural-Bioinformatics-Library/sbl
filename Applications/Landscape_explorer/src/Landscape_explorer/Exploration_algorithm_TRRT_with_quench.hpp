#ifndef _EXPLORATION_ALGORITHM_TRRT_WITH_QUENCH_HPP_
#define _EXPLORATION_ALGORITHM_TRRT_WITH_QUENCH_HPP_

#ifndef _EXPLORATION_ALGORITHM_TRRT_HPP_
#include "Exploration_algorithm_TRRT.hpp"
#endif

template <class ELSampleType, class SampleSelector, class SampleExtender, class IsLowerSample, class Quencher>
class T_Exploration_algorithm_TRRT_with_quench : public T_Exploration_algorithm_TRRT<ELSampleType, SampleSelector, SampleExtender>
{
public:

  typedef T_Exploration_algorithm_TRRT_with_quench<ELSampleType, SampleSelector, SampleExtender, IsLowerSample, Quencher> Self;

  typedef T_Exploration_algorithm_TRRT<ELSampleType, SampleSelector, SampleExtender>                      Base;

  typedef std::multiset<typename Base::EL_sample_type*, IsLowerSample>                                    EL_sample_type_set;

private:

  Quencher                       m_quencher;

  EL_sample_type_set             m_minima;

  typename Base::EL_sample_type* m_last_minimum;

public:
  
  inline T_Exploration_algorithm_TRRT_with_quench(void)
    : Base(),
      m_last_minimum(NULL)
  {
  }
      
private:
  
  inline typename Base::EL_sample_type* get_quenched_sample(typename Base::EL_sample_type* s)
  {
    std::pair<bool, typename Base::EL_sample_type*> p = this->m_quencher(s);
    if(p.first)
      {
	p.second->set_height();
	return p.second;
      }
    else
      return NULL;
  }

public:

  template <class ExplorationParameters>
  inline void insert(ExplorationParameters& parameters, typename Base::EL_sample_type* s)
  {
    Base::insert(parameters, s);
    
    //Quench the inserted sample and record the minimum if successfuly
    //quenched and not already existing.
    
    typename Base::EL_sample_type* q = this->get_quenched_sample(s);
    if(q == NULL)
      {
	this->m_last_minimum = NULL;
	return;
      }
    q->set_height();
    
    std::pair<typename EL_sample_type_set::const_iterator, typename EL_sample_type_set::const_iterator>
      equal_range = this->m_minima.equal_range(q);

    for(typename EL_sample_type_set::const_iterator it = equal_range.first; it != equal_range.second; it++)
      if(parameters.are_identical(q, *it))
	{
	  delete q;
	  this->m_last_minimum = NULL;
	  return;
	}
      
    //Otherwise, q is definitively not found in the minima, we insert it.
    this->m_minima.insert(q);
    this->m_last_minimum = q;
  }
  
  inline typename Base::EL_sample_type* get_last_minimum(void)
  {
    return this->m_last_minimum;
  }

  template <class OutputIterator>
  inline OutputIterator get_minima(OutputIterator out)const
  {
    return std::copy(this->m_minima.begin(), this->m_minima.end(), out);
  }
  
};

#endif
