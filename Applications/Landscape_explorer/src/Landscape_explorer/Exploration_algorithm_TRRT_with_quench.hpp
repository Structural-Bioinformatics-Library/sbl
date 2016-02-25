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

#ifndef _EXPLORATION_ALGORITHM_TRRT_WITH_QUENCH_HPP_
#define _EXPLORATION_ALGORITHM_TRRT_WITH_QUENCH_HPP_

/**
\file Exploration_algorithm_TRRT_with_quench.hpp

   \brief Model of exploration algorithm for TRRT where samples are quenched before inserted.

   \author Frederic Cazals and Tom Dreyfus and Christine Roth

*/

#ifndef _EXPLORATION_ALGORITHM_TRRT_HPP_
#include "Exploration_algorithm_TRRT.hpp"
#endif

//List of classes
template <class ELSampleType, class SampleSelector, class SampleExtender, class IsLowerSample, class Quencher>
class T_Exploration_algorithm_TRRT_with_quench;

/**
   \sbl_add_package_internal_class{Landscape_explorer,

   \class T_Exploration_algorithm_TRRT_with_quench

   \brief  Model of exploration algorithm for TRRT where samples are quenched before inserted.

   \details It inherits from the class T_Exploration_algorithm_TRRT
   and re-implements the
   T_Exploration_algorithm_TRRT_with_quench::insert for possibly
   inserting the sample and its quenched version. It maintains a
   second database of quenched samples. Each time a quenched sample
   has to be inserted\, it is first checked that it has not yet been
   inserted in this second database.

   \tparam ELSampleType Representation of an elevated conformation (has to define a method get_point returning its representation as a D-dimensional point).

   \tparam SampleSelector Selector engine used with the base TRRT algorithm -- see T_Sample_selector_for_TRRT .

   \tparam SampleExtender Extender engine used with the base TRRT algorithm -- see T_Sample_extender_for_TRRT .

   \tparam IsLowerSample Predicate comparing two conformations w.r.t their energy (used for checking if a conformation already exists)

   \tparam Quencher Minimizer functor finding the quenched conformations -- see \sbl_ref_package{Real_value_function_minimizer} .
   }
*/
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
