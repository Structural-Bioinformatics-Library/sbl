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
#ifndef _SBL_GT_CLUSTER_ENGINE_K_MEANS_SEED_SELECTORS_HPP_
#define _SBL_GT_CLUSTER_ENGINE_K_MEANS_SEED_SELECTORS_HPP_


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
    template <class PointType, class VectorType>                  class T_Cluster_engine_k_means_point_selector_random;
    template <class PointType, class VectorType, class Distance>  class T_Cluster_engine_k_means_point_selector_plus_plus;
    template <class PointType, class VectorType, class Distance>  class T_Cluster_engine_k_means_point_selector_minimax;
    
    /**
       \sbl_add_package_main_class{Cluster_engines, T_Cluster_engine_k_means_point_selector_random,
       Select randomly the initial centers of mass for k-means algorithm.,

       \details 
       It uses a uniform distribution for generating the centers of mass .

       \tparam PointType Representation of a point.
       \tparam VectorType Representation of a vector.
       }
    */
    template <class PointType, class VectorType>
    class T_Cluster_engine_k_means_point_selector_random{
      //Types
    public:

      typedef T_Cluster_engine_k_means_point_selector_random<PointType, VectorType> Self;
      
      //! \name Attributes
      //! @{

    public:
      
      std::random_device m_rd;
      std::mt19937       m_rng;// random-number engine used (Mersenne-Twister in this case)
      
      //! @}
      //! \name Constructors
      //! @{

    public:

      inline T_Cluster_engine_k_means_point_selector_random(void);
      inline T_Cluster_engine_k_means_point_selector_random(int generator);
      inline T_Cluster_engine_k_means_point_selector_random(const Self& other);
      
      //! @}
      //! \name Functor
      //! @{

    public:

      template <class InputIterator, class OutputIterator>
      OutputIterator operator()(std::size_t k, InputIterator begin, InputIterator end, OutputIterator out);
      //! @}
      
    };//end class T_Cluster_engine_k_means_point_selector_random

    /**
       \sbl_add_package_main_class{Cluster_engines, T_Cluster_engine_k_means_point_selector_plus_plus,
       Select initial centers of mass using the ++ strategy.,

       \details 
       Select initial centers of mass using the ++ strategy.
       
       \tparam PointType Representation of a point.
       \tparam VectorType Representation of a vector.
       \tparam Distance Compute the distance between a point and a center of mass.
       }
    */
    template <class PointType, class VectorType, class Distance>
    class T_Cluster_engine_k_means_point_selector_plus_plus{
      //Types
      
    public:
      typedef T_Cluster_engine_k_means_point_selector_plus_plus<PointType, VectorType, Distance> Self;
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
      inline T_Cluster_engine_k_means_point_selector_plus_plus(void);
      inline T_Cluster_engine_k_means_point_selector_plus_plus(int generator);
      inline T_Cluster_engine_k_means_point_selector_plus_plus(const Self& other);
      
      //! @}
      //! \name Functor
      //! @{

    public:

      template <class InputIterator, class OutputIterator>
      OutputIterator operator()(std::size_t k, InputIterator begin, InputIterator end, OutputIterator out);

      //! @}

    };//end class T_Cluster_engine_k_means_point_selector_plus_plus

    /**
       \sbl_add_package_main_class{Cluster_engines, T_Cluster_engine_k_means_point_selector_minimax,
       Select initial centers of mass by maximizing the min distance between centers of mass at each selection step, 
       
       \details Select initial centers of mass by maximizing the min distance between centers of mass at each selection step
       \tparam PointType Representation of a point.
       \tparam VectorType Representation of a vector.
       \tparam Distance Compute the distance between a point and a center of mass.
       }
    */

    template <class PointType, class VectorType, class Distance>
    class T_Cluster_engine_k_means_point_selector_minimax{
      //Types
    public:

      typedef T_Cluster_engine_k_means_point_selector_minimax<PointType, VectorType, Distance> Self;
      typedef PointType                                                                        Point;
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
      inline T_Cluster_engine_k_means_point_selector_minimax(void);
      inline T_Cluster_engine_k_means_point_selector_minimax(int generator);
      inline T_Cluster_engine_k_means_point_selector_minimax(const Self& other);
            
      //! @}
      //! \name Functor
      //! @{

    public:

      template <class InputIterator, class OutputIterator>
      OutputIterator operator()(std::size_t k, InputIterator begin, InputIterator end, OutputIterator out);

      //! @}
      
    };//end class T_Cluster_engine_k_means_point_selector_minimax

// Class T_Cluster_engine_k_means_point_selector_random
//i===============================================================================
    template <class PointType, class VectorType>
    T_Cluster_engine_k_means_point_selector_random<PointType, VectorType>::
    T_Cluster_engine_k_means_point_selector_random(void)
      : m_rd(),
	m_rng(this->m_rd())
    {
    }

    template <class PointType, class VectorType>
    T_Cluster_engine_k_means_point_selector_random<PointType, VectorType>::
    T_Cluster_engine_k_means_point_selector_random(int generator)
    : m_rd(),
      m_rng()
    {
    }

    template <class PointType, class VectorType>
    T_Cluster_engine_k_means_point_selector_random<PointType, VectorType>::
    T_Cluster_engine_k_means_point_selector_random(const Self& other)
    : m_rd(),
      m_rng(other.m_rng)
    {
    }


    template <class PointType, class VectorType>
    template <class InputIterator, class OutputIterator>
    OutputIterator
    T_Cluster_engine_k_means_point_selector_random<PointType, VectorType>::
    operator()(std::size_t k, InputIterator begin, InputIterator end, OutputIterator out)
    {
      // we draw an index at random in the following table; once picked, we exchange it
      // with the index of the last item not picked, at the end of the table
      std::size_t n = std::distance(begin, end);
      std::vector<std::size_t> indices(n);
      for(std::size_t i = 0; i < n; i++)
	indices[i] = i;
  
      std::uniform_int_distribution<std::size_t> dice(0, n-1); // xfc: changed n-> n-1: can only advance of n-1
      for(std::size_t i = 0; i < k; i++)
	{
	  std::size_t rand_index = dice(this->m_rng) % (n - i);// in 0..num_pts-i-1
	  InputIterator it = begin;
	  std::advance(it, indices[rand_index]);
	  *out = *it;
	  std::iter_swap(indices.begin() + rand_index, indices.begin() + n - i -1);
	}
      return out;
    }

// Class T_Cluster_engine_k_means_point_selector_plus_plus
//i===============================================================================
    template <class PointType, class VectorType, class Distance>
    T_Cluster_engine_k_means_point_selector_plus_plus<PointType, VectorType, Distance>::
    T_Cluster_engine_k_means_point_selector_plus_plus(void)
      : m_rd(),
	m_rng(this->m_rd()),
	m_ref()
    {
    }

    template <class PointType, class VectorType, class Distance>
    T_Cluster_engine_k_means_point_selector_plus_plus<PointType, VectorType, Distance>::
    T_Cluster_engine_k_means_point_selector_plus_plus(int generator)
    : m_rd(),
      m_rng(generator),
      m_ref(generator)
    {
    }

    template <class PointType, class VectorType, class Distance>
    T_Cluster_engine_k_means_point_selector_plus_plus<PointType, VectorType, Distance>::
    T_Cluster_engine_k_means_point_selector_plus_plus(const Self& other)
    : m_rd(),
      m_rng(other.m_rng),
      m_ref(other.m_ref)
    {
    }

    template <class PointType, class VectorType, class Distance>
    template <class InputIterator, class OutputIterator>
    OutputIterator
    T_Cluster_engine_k_means_point_selector_plus_plus<PointType, VectorType, Distance>::
    operator()(std::size_t k, InputIterator begin, InputIterator end, OutputIterator out)
    {
      // NB: distances are actually squared distances, see new_distance below
      // Two is the exponent with which the k-means++ theorem is obtained in Arthur et al, SODA paper
      std::size_t n = std::distance(begin, end);
      std::vector<FT> distances(n, (std::numeric_limits<FT>::max)());
      std::vector<FT> distances_cumulative(n);
      std::vector<std::size_t> indices;
      
      // first seed: random input point
      std::uniform_int_distribution<int> dice(0, n-1);//xfc: changed n->n-1: can only advance of n-1
      InputIterator first = begin;
      // indices.push_back(dice(this->m_rng) % n);
      indices.push_back(dice(this->m_rng));         //xfc : removed %n thanks to the change above
      std::advance(first, indices.back());
      *out = *first;
    
      // choice of the remaining k-1 seeds
      for(std::size_t i = 1; i < k; i++){
	  FT cumulated_distances = 0;
	  
	  InputIterator current = begin;
	  std::advance(current, indices.back());
	      
	  // distances holds closest distance that points have, so just test new coming center (i.e. centers.back())
	  std::size_t j = 0;
	  for(InputIterator it = begin; it != end; it++, j++)
	    {
	      FT new_distance = Distance()(*current, *it);
	      new_distance = new_distance*new_distance; // xfc: plus_plus uses squared distances !!!
	      if(new_distance < distances[j])
		distances[j] = new_distance;
	      
	      cumulated_distances += distances[j];
	      distances_cumulative[j] = cumulated_distances;
	    }
      
	  // check whether there is a way to select a new center
	  FT total_probability = distances_cumulative.back(); // last entry in the vector
	  assert(total_probability != 0);
	  
	  std::uniform_real_distribution<double> dicef(0, total_probability);
	  
	  // NB: upper_bound():
	  // Returns an iterator pointing to the first element in the range [first, last) such that value < element 

	  // this can not select end(), since random_ds < total_probability (i.e. distances_cumulative.back())
	  // this can not select an already selected item since either (by considering that upper bounds returns greater)
	  //  - aready selected item is at 0, and its value is 0.0
	  //  - or its value is equal to value of previous element
	  std::size_t index =
	    std::upper_bound(distances_cumulative.begin(),
			     distances_cumulative.end(),
			     dicef(this->m_ref)) -
	    distances_cumulative.begin();
	  
	  InputIterator next = begin;
	  indices.push_back(index);
	  std::advance(next, indices.back());
	  *out = *next;
	}
      
      return out;
    }

// Class T_Cluster_engine_k_means_point_selector_min_max
//i===============================================================================
    template <class PointType, class VectorType, class Distance>
    T_Cluster_engine_k_means_point_selector_minimax<PointType, VectorType, Distance>::
    T_Cluster_engine_k_means_point_selector_minimax(void)
      : m_rd(),
	m_rng(this->m_rd())
    {
    }

    template <class PointType, class VectorType, class Distance>
    T_Cluster_engine_k_means_point_selector_minimax<PointType, VectorType, Distance>::
    T_Cluster_engine_k_means_point_selector_minimax(int generator)
    : m_rd(),
      m_rng(generator)
    {
    }

    template <class PointType, class VectorType, class Distance>
    T_Cluster_engine_k_means_point_selector_minimax<PointType, VectorType, Distance>::
    T_Cluster_engine_k_means_point_selector_minimax(const Self& other)
    : m_rd(),
      m_rng(other.m_rng)
    {
    }
    
    template <class PointType, class VectorType, class Distance>
    template <class InputIterator, class OutputIterator>
    OutputIterator
    T_Cluster_engine_k_means_point_selector_minimax<PointType, VectorType, Distance>::
    operator()(std::size_t k, InputIterator begin, InputIterator end, OutputIterator out)
    {
      std::size_t n = std::distance(begin, end);
      std::vector<Point> centers;
      
      // first seed: random input point
      std::uniform_int_distribution<std::size_t> dice(0, n-1);//xfc: changes n-> n-1: can only advance of n-1
      InputIterator it = begin;
      std::advance(it, dice(this->m_rng));
      centers.push_back(*it);

      //select the remaining centers
      for(std::size_t i = 1; i < k; i++)
	{
	  //for each point, compute the minimal distance towards the selected centers, and keep the maximal one
	  InputIterator max;
	  FT max_d = 0;
	  for(InputIterator it = begin; it != end; it++)
	    {
	      FT min_d = 0;
	      for(unsigned j = 0; j < centers.size(); j++)
		{
		  FT d = Distance()(centers[j], *it);
		  if(j == 0 || d < min_d)
		    min_d = d;
		}
	      if(it == begin || max_d < min_d)
		{
		  max_d = min_d;
		  max = it;
		}
	    }

	  centers.push_back(*max);
	}

      return std::copy(centers.begin(), centers.end(), out);
    }

  }//end namespace GT
  
}//end namespace SBL

#endif
