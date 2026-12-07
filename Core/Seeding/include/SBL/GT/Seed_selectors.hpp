// Copyright (c) 2008-2016 Inria Sophia Antipolis - Méditerranée (France).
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
// This file is provided "as is" and user undertakes to use the file on its own and entire liability. k
// Any express or implied warranties, including, but not limited to, the implied warranties of merchantability 
// and fitness for a particular purpose are disclaimed.
//
// You should have received a copy of the license along with SBL (see LICENSE.txt). 
// If not, see <http://sbl.inria.fr/license>
//
// Author(s)     : Frédéric Cazals
//                 Tom Dreyfus
// Contact       : sbl-contact@inria.fr
//                
//
#ifndef _SBL_GT_SEED_SELECTORS_HPP_
#define _SBL_GT_SEED_SELECTORS_HPP_


/**
   \file Cluster_engine_k_means.hpp
   \brief K means algorithm with different initialization methods.
   \author Frederic Cazals, Tom Dreyfus

   \details 
   <b>Namespace</b>: Modules\n
   <b>Dependency level</b>: 0\n
   <b>Dependency list</b>: None\n
   <b>External Dependency list</b> :

 */

#ifndef _STL_VECTOR_
#define _STL_VECTOR_
#include <vector>
#endif

#ifndef _STL_SET_
#define _STL_SET_
#include <set>
#endif

#ifndef _STL_CMATH_
#define _STL_CMATH_
#include <cmath> 
#endif

#ifndef _STL_LIMITS_
#define _STL_LIMITS_
#include <limits> 
#endif

#ifndef _STL_ALGORITHM_
#define _STL_ALGORITHM_
#include <algorithm> 
#endif

#ifndef _STL_RANDOM_
#define _STL_RANDOM_
#include <random> 
#endif

#ifndef _STL_FSTREAM_
#define _STL_FSTREAM_
#include <fstream> 
#endif

#ifndef _STL_IOSTREAM_
#define _STL_IOSTREAM_
#include <iostream> 
#endif

#ifndef _CGAL_ORIGIN_H_
#define _CGAL_ORIGIN_H_
#include <CGAL/Origin.h>
#endif

#ifndef _BOOST_PROGRAM_OPTIONS_HPP_
#define _BOOST_PROGRAM_OPTIONS_HPP_
#include <boost/program_options.hpp>
#endif

namespace SBL
{
  namespace GT
  {
    template <class Cost>  class T_Seed_selector_random;
    template <class Cost>  class T_Seed_selector_k_means_plus_plus;
    template <class Cost>  class T_Seed_selector_minimax;
    

    /**
       \sbl_add_package_main_class{Seeding, T_Seed_selector_random, Select seeds randomly from data points,
       \tparam Cost Compute the cost for a pair of points
       }
    */
    template <class Cost>
    class T_Seed_selector_random{
      //Types
    public:

      typedef T_Seed_selector_random<Cost> Self;
      typedef double                                                                             FT;

      //! \name Attributes
      //! @{

    public:
      
      std::random_device m_rd;
      std::mt19937       m_rng;// random-number engine used (Mersenne-Twister in this case)
      
      //! @}
      //! \name Constructors
      //! @{

    public:

      inline T_Seed_selector_random(void);
      inline T_Seed_selector_random(int generator);
      inline T_Seed_selector_random(const Self& other);
      
      //! @}
      //! \name Functor
      //! @{

    public:

      template <class InputIterator, class OutputIterator>
      FT operator()(std::size_t k, InputIterator begin, InputIterator end, OutputIterator out) { return operator()(k, begin, end, out, nullptr); };

      template <class InputIterator, class OutputIterator>
      FT operator()(std::size_t k, InputIterator begin, InputIterator end, OutputIterator out, std::vector<unsigned>* labels_out);
      //! @}
      
    };//end class T_Seed_selector_random

    /**
       \sbl_add_package_main_class{Seeding, T_Seed_selector_k_means_plus_plus,
       Select seeds with D2 weighting
       \details 
       Multiple candidates are sampled for each seed and compared using seed inertia
       , i.e. Sum of Squared Errors of datapoints to their closest seed
      
       \tparam Cost Compute the cost for a pair of points
       }
    */
    template <class Cost>
    class T_Seed_selector_k_means_plus_plus{
      //Types
      
    public:
      typedef T_Seed_selector_k_means_plus_plus<Cost> Self;
      typedef double                                                                             FT;

      //! \name Attributes
      //! @{

    private:
      std::random_device         m_rd;
      std::mt19937               m_rng;// random-number engine used (Mersenne-Twister in this case)
      std::default_random_engine m_ref;
      
      //! @}
      //! \name Constructors
      //! @{

    public:
      inline T_Seed_selector_k_means_plus_plus(void);
      inline T_Seed_selector_k_means_plus_plus(int generator);
      inline T_Seed_selector_k_means_plus_plus(const Self& other);
      
      //! @}
      //! \name Functor
      //! @{

    public:

      template <class InputIterator, class OutputIterator>
      FT operator()(std::size_t k, InputIterator begin, InputIterator end, OutputIterator out, std::size_t n_local_trials=1) { return operator()(k, begin, end, out, nullptr, n_local_trials); };

      template <class InputIterator, class OutputIterator>
      FT operator()(std::size_t k, InputIterator begin, InputIterator end, OutputIterator out, std::vector<unsigned>* labels_out, std::size_t n_local_trials=1);

      //! @}

    };//end class T_Seed_selector_k_means_plus_plus

    /**
       \sbl_add_package_main_class{Seeding, T_Seed_selector_minimax,
       Select seeds by maximizing the min cost for seeds at each selection step, 
       \tparam Cost Compute the cost for a pair of points.
       }
    */

    template <class Cost>
    class T_Seed_selector_minimax{
      //Types
    public:

      typedef T_Seed_selector_minimax<Cost> Self;
      typedef double                                                                           FT;
      
      //! \name Attributes
      //! @{

    public:
      std::random_device m_rd;
      std::mt19937       m_rng;// random-number engine used (Mersenne-Twister in this case)
      
      //! @}
      //! \name Constructors
      //! @{

    public:
      inline T_Seed_selector_minimax(void);
      inline T_Seed_selector_minimax(int generator);
      inline T_Seed_selector_minimax(const Self& other);
            
      //! @}
      //! \name Functor
      //! @{

    public:

      template <class InputIterator, class OutputIterator>
      FT operator()(std::size_t k, InputIterator begin, InputIterator end, OutputIterator out) { return operator()(k, begin, end, out, nullptr); };

      template <class InputIterator, class OutputIterator>
      FT operator()(std::size_t k, InputIterator begin, InputIterator end, OutputIterator out, std::vector<unsigned>* labels_out);

      //! @}
      
    };//end class T_Seed_selector_minimax

// Class T_Seed_selector_random
//i===============================================================================
    template <class Cost>
    T_Seed_selector_random<Cost>::
    T_Seed_selector_random(void)
      : m_rd(),
	m_rng(this->m_rd())
    {
    }

    template <class Cost>
    T_Seed_selector_random<Cost>::
    T_Seed_selector_random(int generator)
    : m_rd(),
      m_rng(generator)
    {
    }

    template <class Cost>
    T_Seed_selector_random<Cost>::
    T_Seed_selector_random(const Self& other)
    : m_rd(),
      m_rng(other.m_rng)
    {
    }


    template <class Cost>
    template <class InputIterator, class OutputIterator>
    typename T_Seed_selector_random<Cost>::FT
    T_Seed_selector_random<Cost>::
    operator()(std::size_t k, InputIterator begin, InputIterator end, OutputIterator out, std::vector<unsigned>* labels_out)
    {
      // we draw an index at random in the following table; once picked, we exchange it
      // with the index of the last item not picked, at the end of the table
      std::size_t n = std::distance(begin, end);
      std::vector<std::size_t> seed_indices;
      std::vector<std::size_t> indices(n);
      for(std::size_t i = 0; i < n; i++)
	indices[i] = i;

 
      std::uniform_int_distribution<std::size_t> dice(0, n-1); 

      // select seed at random
      for(std::size_t i = 0; i < k; i++)
	{
	  std::size_t rand_index = dice(this->m_rng) % (n - i);// in 0..num_pts-i-1
	  InputIterator it = begin;
	  std::advance(it, indices[rand_index]);
    seed_indices.push_back(rand_index);
	  *out = *it;
	  std::iter_swap(indices.begin() + rand_index, indices.begin() + n - i -1);
	}
  
    FT sse = -1;

    if (labels_out != nullptr){
    	//for each point, find closest seed    
      sse = 0;
      for(InputIterator it = begin; it != end; it++){
        FT best_cost = 0;
        unsigned best_seed_index = 0;

        for(unsigned j = 0; j < seed_indices.size(); j++){
          InputIterator seed = begin;
          std::advance(seed, seed_indices[j]);
          FT cost = Cost()(*seed, *it);

          if(j == 0 || cost < best_cost){
            best_cost = cost;
            best_seed_index = j;
          }
          
        }
        sse += best_cost;
        (*labels_out).push_back(best_seed_index);
      }
    }
  
      return sse;
    }

// Class T_Seed_selector_k_means_plus_plus
//i===============================================================================
    template <class Cost>
    T_Seed_selector_k_means_plus_plus<Cost>::
    T_Seed_selector_k_means_plus_plus(void)
      : m_rd(),
	m_rng(this->m_rd()),
	m_ref(this->m_rd())
    {
    }

    template <class Cost>
    T_Seed_selector_k_means_plus_plus<Cost>::
    T_Seed_selector_k_means_plus_plus(int generator)
    : m_rd(),
      m_rng(generator),
      m_ref(generator)
    {
    }

    template <class Cost>
    T_Seed_selector_k_means_plus_plus<Cost>::
    T_Seed_selector_k_means_plus_plus(const Self& other)
    : m_rd(),
      m_rng(other.m_rng),
      m_ref(other.m_ref)
    {
    }

    template <class Cost>
    template <class InputIterator, class OutputIterator>
    typename T_Seed_selector_k_means_plus_plus<Cost>::FT
    T_Seed_selector_k_means_plus_plus<Cost>::
    operator()(std::size_t k, InputIterator begin, InputIterator end, OutputIterator out, std::vector<unsigned>* labels_out, std::size_t n_local_trials)
    {
      std::size_t n = std::distance(begin, end);
      std::vector<FT> costs(n, (std::numeric_limits<FT>::max)());
      std::vector<FT> costs_cumulative(n);

      // first seed: random input point
      std::uniform_int_distribution<int> dice(0, n-1);
      InputIterator first = begin;
      *out = *first;
 
      std::size_t idx = 0;
  	  for(InputIterator it = begin; it != end; it++, idx++) { costs[idx] = Cost()(*first, *it); }    
      std::vector<unsigned> closest_seed(n, 0);

     
      FT sse = 0;
      // choice of the remaining k-1 seeds
      for(std::size_t i = 1; i < k; i++){
	  FT cumulated_costs = 0;
	  
	  std::size_t j = 0;
	  for(InputIterator it = begin; it != end; it++, j++)
	    {
	      cumulated_costs += costs[j];
	      costs_cumulative[j] = cumulated_costs;
	    }
      
	  // check whether there is a way to select a new seed
	  FT total_probability = costs_cumulative.back(); // last entry in the vector
	  assert(total_probability != 0);
	  
	  std::uniform_real_distribution<double> dicef(0, total_probability);
	  
	  // NB: upper_bound():
	  // Returns an iterator pointing to the first element in the range [first, last) such that value < element 

	  // this can not select end(), since random_ds < total_probability (i.e. costs_cumulative.back())
	  // this can not select an already selected item since either (by considering that upper bounds returns greater)
	  //  - aready selected item is at 0, and its value is 0.0
	  //  - or its value is equal to value of previous element
    
    std::size_t best_candidate_index;
    FT best_sse = (std::numeric_limits<FT>::max)();
    std::vector<FT> best_costs;
    std::vector<unsigned> best_closest_seed;

    for (unsigned t = 0; t < n_local_trials; t++){
        FT dic =dicef(this->m_ref);
        std::size_t candidate_index =
          std::upper_bound(costs_cumulative.begin(),
              costs_cumulative.end(),
              dic) -
          costs_cumulative.begin();
        

        // Compute SSE of datapoints to closest seeds
        FT new_sse = 0;
        std::vector<FT> new_costs = costs;
        std::vector<unsigned> new_closest_seed = closest_seed;

        std::size_t j = 0;
      	for(InputIterator it = begin; it != end; it++, j++)
	      {
          InputIterator candidate = begin;
          std::advance(candidate, candidate_index);
              
          FT new_cost = Cost()(*candidate, *it);
          
          if(new_cost < costs[j]){
            new_costs[j] = new_cost;
            new_closest_seed[j] = i;
            new_sse += new_cost;
          }
          else{
            new_sse += costs[j];
          }
        }

        // Best seed is the one that provides lowest SSE
        if (new_sse < best_sse){
          best_sse = new_sse;
          best_costs = new_costs;
          best_closest_seed = new_closest_seed;
          best_candidate_index = candidate_index;
        }
    }

    sse = best_sse;
    costs = best_costs;
    closest_seed = best_closest_seed;

	  InputIterator next = begin;
	  std::advance(next, best_candidate_index);
	  *out = *next;
	}

      if (labels_out != nullptr) { *labels_out = closest_seed; }    
      return sse;
    }

// Class T_Seed_selector_min_max
//i===============================================================================
    template <class Cost>
    T_Seed_selector_minimax<Cost>::
    T_Seed_selector_minimax(void)
      : m_rd(),
	m_rng(this->m_rd())
    {
    }

    template <class Cost>
    T_Seed_selector_minimax<Cost>::
    T_Seed_selector_minimax(int generator)
    : m_rd(),
      m_rng(generator)
    {
    }

    template <class Cost>
    T_Seed_selector_minimax<Cost>::
    T_Seed_selector_minimax(const Self& other)
    : m_rd(),
      m_rng(other.m_rng)
    {
    }
    
    template <class Cost>
    template <class InputIterator, class OutputIterator>
    typename T_Seed_selector_minimax<Cost>::FT
    T_Seed_selector_minimax<Cost>::
    operator()(std::size_t k, InputIterator begin, InputIterator end, OutputIterator out, std::vector<unsigned>* labels_out)
    {
      std::size_t n = std::distance(begin, end);
      std::vector<std::size_t> seed_indices;

      // first seed: random input point
      std::uniform_int_distribution<std::size_t> dice(0, n-1);
      InputIterator first = begin;
      seed_indices.push_back(dice(this->m_rng));
      std::advance(first, seed_indices.back());
      *out = *first;

      //select the remaining seeds
      for(std::size_t i = 1; i < k; i++)
	{
	  //for each point, compute the minimal cost towards the selected seeds, and keep the maximal one
	  InputIterator max;
	  FT max_cost = 0;

    std::size_t index = 0;
    std::size_t max_index = 0;
    
	  for(InputIterator it = begin; it != end; it++, index++)
	    {
	      FT min_cost = 0;
	      for(unsigned j = 0; j < seed_indices.size(); j++)
		{
      InputIterator seed = begin;
      std::advance(seed, seed_indices[j]);
		  FT cost = Cost()(*seed, *it);

		  if(j == 0 || cost < min_cost)
		    min_cost = cost;
		}
	      if(it == begin || max_cost < min_cost)
		{
		  max_cost = min_cost;
		  max = it;
      max_index = index;
		}
	    }
	  *out = *max;
    seed_indices.push_back(max_index);
	}

  
    double sse = -1;

    if (labels_out != nullptr){
    	//for each point, find closest seed    
      sse = 0;
      for(InputIterator it = begin; it != end; it++){
        FT best_cost = 0;
        unsigned best_seed_index = 0;

        for(unsigned j = 0; j < seed_indices.size(); j++){
          InputIterator seed = begin;
          std::advance(seed, seed_indices[j]);
          FT cost = Cost()(*seed, *it);

          if(j == 0 || cost < best_cost){
            best_cost = cost;
            best_seed_index = j;
          }
          
        }
        sse += best_cost;
        (*labels_out).push_back(best_seed_index);
      }
    }
  
      return sse;
    }

  }//end namespace GT
  
}//end namespace SBL

#endif
