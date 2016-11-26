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
// This file is provided "as is" and user undertakes to use the file on its own and entire liability. 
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
#ifndef _SBL_GT_CLUSTER_ENGINE_K_MEANS_HPP_
#define _SBL_GT_CLUSTER_ENGINE_K_MEANS_HPP_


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

namespace SBL
{

  namespace GT
  {

    template <class GeometricKernel>
    class T_Cluster_engine_k_means_center_of_mass;
    template <class GeometricKernel>
    class T_Cluster_engine_k_means_point_selector_random;
    template <class GeometricKernel, class Distance>
    class T_Cluster_engine_k_means_point_selector_plus_plus;
    template <class GeometricKernel, class Distance>
    class T_Cluster_engine_k_means_point_selector_minimax;
    template <class GeometricKernel, class Distance>
    class T_Cluster_engine_k_means;
        
    /**
       \sbl_add_package_internal_class{Cluster_engines, 
       \class T_Cluster_engine_k_means_center_of_mass
       \brief Representation of a center of mass in k-means algorithm.
       \details The representation used for a center. must provide a
       += operation since we accumulate points on a center.
       
       \tparam GeometricKernel Traits class defining the types Point_d and Vector_d.

       }
    */
    template <class GeometricKernel>
    class T_Cluster_engine_k_means_center_of_mass
    {

      //Types
      
    public:

      typedef T_Cluster_engine_k_means_center_of_mass<GeometricKernel> Self;

      typedef typename GeometricKernel::Point_d         Point;

      typedef typename GeometricKernel::Vector_d        Vector;

      typedef typename GeometricKernel::FT              FT;
      
      //! \name Attributes
      //! @{
  
    private:
      
      Point       m_center_of_mass;
      
      Vector      m_next_center_of_mass;

      std::size_t m_n_next;
      
      //! @}
      //! \name Constructors
      //! @{

    public:

      //! Initialize the center of mass at the origin in a D-dimensional space.
      inline T_Cluster_engine_k_means_center_of_mass(unsigned d);

      //! Initialize the center of mass from a unique point.
      inline T_Cluster_engine_k_means_center_of_mass(const Point& p);

      //! Initialize the center of mass from another center of mass.
      inline T_Cluster_engine_k_means_center_of_mass(const Vector& center_of_mass);
            
      //! @}
      //! \name Accessors
      //! @{

    public:

      inline const Point& get(void)const;

      inline void add_next(const Point& p);

      inline Self get_next(void)const;
      
      //! @}
      
    };//end class T_Cluster_engine_k_means_center_of_mass
    
    /**
       \sbl_add_package_main_class{Cluster_engines, T_Cluster_engine_k_means_point_selector_random,
       Select randomly the initial centers of mass for k-means algorithm.,

       \details 
       
       It uses a uniform distribution for generating the centers of mass .

       \tparam GeometricKernel Traits class defining geometric types as Point_d and Vector_d.
       }
    */
    template <class GeometricKernel>
    class T_Cluster_engine_k_means_point_selector_random
    {

      //Types
      
    public:

      typedef T_Cluster_engine_k_means_point_selector_random<GeometricKernel> Self;

      typedef T_Cluster_engine_k_means_center_of_mass<GeometricKernel>        Center_of_mass;
      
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

      inline T_Cluster_engine_k_means_point_selector_random(std::size_t generator);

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
       Select initial centers of mass using the ++ strategy.

       \details 
       
       Select initial centers of mass using the ++ strategy.


       \tparam GeometricKernel Traits class defining geometric types as Point_d and Vector_d.

       \tparam Distance Compute the distance between a point and a center of mass.
       }
    */
    template <class GeometricKernel, class Distance>
    class T_Cluster_engine_k_means_point_selector_plus_plus
    {

      //Types
      
    public:

      typedef T_Cluster_engine_k_means_point_selector_plus_plus<GeometricKernel, Distance> Self;
      
      typedef T_Cluster_engine_k_means_center_of_mass<GeometricKernel>                     Center_of_mass;

      typedef typename GeometricKernel::FT                                  FT;

      
      //! \name Attributes
      //! @{

    private:
      
      std::default_random_engine m_ref;
      
      std::random_device         m_rd;
      
      std::mt19937               m_rng;// random-number engine used (Mersenne-Twister in this case)
      
      //! @}
      //! \name Constructors
      //! @{

    public:

      inline T_Cluster_engine_k_means_point_selector_plus_plus(void);

      inline T_Cluster_engine_k_means_point_selector_plus_plus(std::size_t generator);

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

       \tparam GeometricKernel Traits class defining geometric types as Point_d and Vector_d.

       \tparam Distance Compute the distance between a point and a center of mass.
       }
    */
    template <class GeometricKernel, class Distance>
    class T_Cluster_engine_k_means_point_selector_minimax
    {

      //Types
      
    public:

      typedef T_Cluster_engine_k_means_point_selector_minimax<GeometricKernel, Distance> Self;
      
      typedef T_Cluster_engine_k_means_center_of_mass<GeometricKernel>                   Center_of_mass;

      typedef typename GeometricKernel::FT                                               FT;
      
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

      inline T_Cluster_engine_k_means_point_selector_minimax(std::size_t generator);

      inline T_Cluster_engine_k_means_point_selector_minimax(const Self& other);
            
      //! @}
      //! \name Functor
      //! @{

    public:

      template <class InputIterator, class OutputIterator>
      OutputIterator operator()(std::size_t k, InputIterator begin, InputIterator end, OutputIterator out);

      //! @}
      
    };//end class T_Cluster_engine_k_means_point_selector_minimax
    
    /**
       \sbl_add_package_main_class{Cluster_engines, T_Cluster_engine_k_means,
       K-means algorithm,
       
       \details 

       Centers are stored in a vector. At the end of each iteration\,
       each center is replaced by the center of mass of points
       assigned to it. Note that the com is actually computed by
       accumulating the coords of points during the assignment\, with
       proper normalization once all assignments have been done.
       
      The assignment of points to centers is recorded indirectly. That
      is\, we maintain a vector (point2center_index) whose i-th entry
      is an iterator (pointer) onto the vector of centers.

      Complexity-wise\, the assignment of points to centers is made in
      a linear pass. we do not use a search DS since the centers only
      "live" one iteration.

      \tparam GeometricKernel Traits class defining the types Poin_d and Vector_d.

       \tparam Distance Compute the distance between two points.

       }
    */
    template <class GeometricKernel, class Distance>
    class T_Cluster_engine_k_means
    {

      //Types
      
    public:

      typedef T_Cluster_engine_k_means<GeometricKernel, Distance> Self;
        
      typedef T_Cluster_engine_k_means_center_of_mass<GeometricKernel>           Center_of_mass;

      typedef typename GeometricKernel::Point_d                   Point;

      typedef typename GeometricKernel::FT                        FT;
      
      //! \name Attributes
      //! @{

    private:
  
      std::size_t    m_max_iter;

      //! @}
      //! \name Constructors
      //! @{

    public:
      
      inline T_Cluster_engine_k_means(void);
      
      //! @}
      //! \name Functor
      //! @{

    public:

      template <class PointSelector, class InputIterator, class OutputIterator>
      inline FT operator()(std::size_t k, PointSelector& selector, InputIterator begin, InputIterator end, OutputIterator out);
      
      //! @}
      //! \name Parameters
      //! @{

    public:

      inline void set_maximal_number_of_iterations(std::size_t max);
      
      //! @}
      //! \name Internal Methods
      //! @{

    private:
      
      // Return the index--in the vector centers--of the center grabbing point p
      inline std::size_t  assign_point_to_center(const Point& p, std::vector<Center_of_mass>& centers)const;
  
      // Assign all points to centers, and return the num of points whose center changed
      template <class InputIterator>
      inline std::size_t assign_points_to_centers(std::size_t iteration_index, InputIterator begin, InputIterator end, std::vector<Center_of_mass>& centers, std::vector<std::size_t>& p2c_map)const;

      // Compute the main stat: sum of distances of points to their centers
      template <class InputIterator>
      inline FT compute_sum_of_distances_to_centers(InputIterator begin, InputIterator end, const std::vector<Center_of_mass>& centers, const std::vector<std::size_t>& p2c_map)const;
      
      //! @}
      //! \name Print
      //! @{

    public:

      //Get the centers of mass
      template <class PointsIterator, class ClustersIterator, class OutputIterator>
      inline OutputIterator get_centers_of_mass(PointsIterator p_begin, PointsIterator p_end, ClustersIterator c_begin, ClustersIterator c_end, OutputIterator out)const;

      // Write clusters and centers to files
      template <class InputIterator>
      inline std::ostream& dump_clusters(InputIterator begin, InputIterator end, std::ostream& out)const;
      
      template <class InputIterator>
      inline std::ostream& dump_centers(InputIterator begin, InputIterator end, std::ostream& out)const;
      
    };//end class T_Cluster_engine_k_means

    // Implementation

    template <class GeometricKernel>
    T_Cluster_engine_k_means_center_of_mass<GeometricKernel>::
    T_Cluster_engine_k_means_center_of_mass(unsigned d)
      : m_center_of_mass(Point(d, CGAL::ORIGIN)),
	m_next_center_of_mass(Point(d, CGAL::ORIGIN) - Point(d, CGAL::ORIGIN)),
	m_n_next(0)
    {
    }

    template <class GeometricKernel>
    T_Cluster_engine_k_means_center_of_mass<GeometricKernel>::
    T_Cluster_engine_k_means_center_of_mass(const Point& p)
      : m_center_of_mass(p),
	m_next_center_of_mass(Point(p.dimension(), CGAL::ORIGIN) - Point(p.dimension(), CGAL::ORIGIN)),
	m_n_next(0)	
    {
    }

    template <class GeometricKernel>
    T_Cluster_engine_k_means_center_of_mass<GeometricKernel>::
    T_Cluster_engine_k_means_center_of_mass(const Vector& center_of_mass)
      : m_center_of_mass(center_of_mass.dimension(), center_of_mass.cartesian_begin(), center_of_mass.cartesian_end()),
	m_next_center_of_mass(Point(center_of_mass.dimension(), CGAL::ORIGIN) - Point(center_of_mass.dimension(), CGAL::ORIGIN)),
	m_n_next(0)	
    {
    }

    template <class GeometricKernel>
    void
    T_Cluster_engine_k_means_center_of_mass<GeometricKernel>::
    add_next(const Point& p)
    {
      this->m_next_center_of_mass += (p - CGAL::ORIGIN);
      this->m_n_next++;
    }
    
    template <class GeometricKernel>
    T_Cluster_engine_k_means_center_of_mass<GeometricKernel>
    T_Cluster_engine_k_means_center_of_mass<GeometricKernel>::
    get_next(void)const
    {
      return Self(this->m_next_center_of_mass / FT(this->m_n_next));
    }

    template <class GeometricKernel>
    const typename T_Cluster_engine_k_means_center_of_mass<GeometricKernel>::Point&
    T_Cluster_engine_k_means_center_of_mass<GeometricKernel>::
    get(void)const
    {
      return this->m_center_of_mass;
    }

    template <class GeometricKernel>
    T_Cluster_engine_k_means_point_selector_random<GeometricKernel>::
    T_Cluster_engine_k_means_point_selector_random(void)
      : m_rd(),
	m_rng(this->m_rd())
    {
    }

    template <class GeometricKernel>
    T_Cluster_engine_k_means_point_selector_random<GeometricKernel>::
    T_Cluster_engine_k_means_point_selector_random(std::size_t generator)
    : m_rd(),
      m_rng(generator)
    {
    }

    template <class GeometricKernel>
    T_Cluster_engine_k_means_point_selector_random<GeometricKernel>::
    T_Cluster_engine_k_means_point_selector_random(const Self& other)
    : m_rd(),
      m_rng(other.m_rng)
    {
    }


    template <class GeometricKernel>
    template <class InputIterator, class OutputIterator>
    OutputIterator
    T_Cluster_engine_k_means_point_selector_random<GeometricKernel>::
    operator()(std::size_t k, InputIterator begin, InputIterator end, OutputIterator out)
    {
      // we draw an index at random in the following table; once picked, we exchange it
      // with the index of the last item not picked, at the end of the table
      std::size_t n = std::distance(begin, end);
      std::vector<std::size_t> indices(n);
      for(std::size_t i = 0; i < n; i++)
	indices[i] = i;
  
      std::uniform_int_distribution<std::size_t> dice(0, n);
  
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

    template <class GeometricKernel, class Distance>
    T_Cluster_engine_k_means_point_selector_plus_plus<GeometricKernel, Distance>::
    T_Cluster_engine_k_means_point_selector_plus_plus(void)
      : m_rd(),
	m_rng(this->m_rd()),
	m_ref()
    {
    }

    template <class GeometricKernel, class Distance>
    T_Cluster_engine_k_means_point_selector_plus_plus<GeometricKernel, Distance>::
    T_Cluster_engine_k_means_point_selector_plus_plus(std::size_t generator)
    : m_rd(),
      m_rng(generator),
      m_ref(generator)
    {
    }

    template <class GeometricKernel, class Distance>
    T_Cluster_engine_k_means_point_selector_plus_plus<GeometricKernel, Distance>::
    T_Cluster_engine_k_means_point_selector_plus_plus(const Self& other)
    : m_rd(),
      m_rng(other.m_rng),
      m_ref(other.m_ref)
    {
    }

    template <class GeometricKernel, class Distance>
    template <class InputIterator, class OutputIterator>
    OutputIterator
    T_Cluster_engine_k_means_point_selector_plus_plus<GeometricKernel, Distance>::
    operator()(std::size_t k, InputIterator begin, InputIterator end, OutputIterator out)
    {
      std::size_t n = std::distance(begin, end);
      std::vector<FT> distances(n, (std::numeric_limits<FT>::max)());
      std::vector<FT> distances_cumulative(n);
      std::vector<std::size_t> indices;
    
      std::uniform_int_distribution<int> dice(0, n);
    
      InputIterator first = begin;
      indices.push_back(dice(this->m_rng) % n);
      std::advance(first, indices.back());
      *out = *first;
    
      for(std::size_t i = 1; i < k; i++)
	{
	  FT cumulated_distances = 0;
	  
	  InputIterator current = begin;
	  std::advance(current, indices.back());
	      
	  // distances holds closest distance that points have, so just test new coming center (i.e. centers.back())
	  std::size_t j = 0;
	  for(InputIterator it = begin; it != end; it++, j++)
	    {
	      FT new_distance = Distance()(*current, *it);
	      if(new_distance < distances[j])
		distances[j] = new_distance;
	      
	      cumulated_distances += distances[j];
	      distances_cumulative[j] = cumulated_distances;
	    }
      
	  // check whether there is a way to select a new center
	  FT total_probability = distances_cumulative.back();
	  assert(total_probability != 0);
	  
	  std::uniform_real_distribution<double> dicef(0, total_probability);
	  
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

    template <class GeometricKernel, class Distance>
    T_Cluster_engine_k_means_point_selector_minimax<GeometricKernel, Distance>::
    T_Cluster_engine_k_means_point_selector_minimax(void)
      : m_rd(),
	m_rng(this->m_rd())
    {
    }

    template <class GeometricKernel, class Distance>
    T_Cluster_engine_k_means_point_selector_minimax<GeometricKernel, Distance>::
    T_Cluster_engine_k_means_point_selector_minimax(std::size_t generator)
    : m_rd(),
      m_rng(generator)
    {
    }

    template <class GeometricKernel, class Distance>
    T_Cluster_engine_k_means_point_selector_minimax<GeometricKernel, Distance>::
    T_Cluster_engine_k_means_point_selector_minimax(const Self& other)
    : m_rd(),
      m_rng(other.m_rng)
    {
    }
    
    template <class GeometricKernel, class Distance>
    template <class InputIterator, class OutputIterator>
    OutputIterator
    T_Cluster_engine_k_means_point_selector_minimax<GeometricKernel, Distance>::
    operator()(std::size_t k, InputIterator begin, InputIterator end, OutputIterator out)
    {
      std::size_t n = std::distance(begin, end);

      std::vector<Center_of_mass> centers;
      
      std::uniform_int_distribution<std::size_t> dice(0, n);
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
		  FT d = Distance()(centers[j].get(), *it);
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
   
    
    // Constructor; also runs the calculation
    template <class GeometricKernel, class Distance>
    T_Cluster_engine_k_means<GeometricKernel, Distance>::
    T_Cluster_engine_k_means(void)
      : m_max_iter(10)
    {
    }
   
    template <class GeometricKernel, class Distance>
    void
    T_Cluster_engine_k_means<GeometricKernel, Distance>::
    set_maximal_number_of_iterations(std::size_t max)
    {
      this->m_max_iter = max;
    }

    // Constructor; also runs the calculation
    template <class GeometricKernel, class Distance>
    template <class PointSelector, class InputIterator, class OutputIterator>
    typename T_Cluster_engine_k_means<GeometricKernel, Distance>::FT
    T_Cluster_engine_k_means<GeometricKernel, Distance>::
    operator()(std::size_t k, PointSelector& selector, InputIterator begin, InputIterator end, OutputIterator out)
    {
      std::size_t n = std::distance(begin, end);
      assert(!(n < k));

      std::vector<Center_of_mass> centers;
      selector(k, begin, end, std::back_inserter(centers));

      std::vector<std::size_t> p2c_map(n, 0);// index of the center (in centers) grabbing each point
      // iterate until convergence (assignment of points to centers is stable), or num iter reached
      std::size_t num_iters = 0;
      std::size_t num_changes = 0;

      num_changes = this->assign_points_to_centers(num_iters, begin, end, centers, p2c_map);
      num_iters++;
      
      while(0 < num_changes && num_iters < this->m_max_iter)
	{
	  num_changes = this->assign_points_to_centers(num_iters, begin, end, centers, p2c_map);
	  num_iters++;
	}

      std::copy(p2c_map.begin(), p2c_map.end(), out);

      return this->compute_sum_of_distances_to_centers(begin, end, centers, p2c_map);
    }

    // Return the index--in the vector centers--of the center grabbing point p
    template <class GeometricKernel, class Distance>
    std::size_t T_Cluster_engine_k_means<GeometricKernel, Distance>::
    assign_point_to_center(const Point& p, std::vector<Center_of_mass>& centers)const
    {
      FT d = 0;
      FT dmin = std::numeric_limits<double>::max();
      std::size_t dmin_index = 0;
    
      for(std::size_t i = 0 ; i < centers.size(); i++)
	{
	  d = Distance()(p, centers[i].get());
	  if (d < dmin)
	    { 
	      dmin = d;
	      dmin_index = i;
	    }
	}
      
      centers[dmin_index].add_next(p);
      return dmin_index;
    }

    // Assign all points to centers, and return the num of points whose center changed
    template <class GeometricKernel, class Distance>
    template <class InputIterator>
    std::size_t T_Cluster_engine_k_means<GeometricKernel, Distance>::
    assign_points_to_centers(std::size_t iteration_index, InputIterator begin, InputIterator end, std::vector<Center_of_mass>& centers, std::vector<std::size_t>& p2c_map)const
    {
      std::size_t i = 0;
      std::size_t n = std::distance(begin, end);
      std::size_t num_changes = (iteration_index == 0) ? n : 0;
    
      // For each point, find its center, and store the information
      for(InputIterator it = begin; it != end; it++, i++)
	{

	  std::size_t dmin_index = this->assign_point_to_center(*it, centers);

	  // init step: assign each sample to each center
	  if(iteration_index == 0)
	    p2c_map[i] = dmin_index;
	  // now, we also need to check whether the center changed for that sample
	  else
	    if(dmin_index != p2c_map[i])
	      {
		p2c_map[i] = dmin_index;
		num_changes++;
	      }
	}
      
      // For each center, update the com
      if(0 < num_changes)
	{
	  for(std::size_t i = 0; i < centers.size(); i++)
	    centers[i] = centers[i].get_next();
	} 
      
      return num_changes;
    }

    // Compute the main stat: sum of distances of points to their centers
    template <class GeometricKernel, class Distance>
    template <class InputIterator>
    typename T_Cluster_engine_k_means<GeometricKernel, Distance>::FT
    T_Cluster_engine_k_means<GeometricKernel, Distance>::
    compute_sum_of_distances_to_centers(InputIterator begin, InputIterator end, const std::vector<Center_of_mass>& centers, const std::vector<std::size_t>& p2c_map)const
    {
      FT sum = 0;
      std::size_t i = 0;
      for(InputIterator it = begin; it != end; it++, i++)
	sum += Distance()(*it, centers[p2c_map[i]].get());
      return sum;
    }
    
    template <class GeometricKernel, class Distance>
    template <class PointsIterator, class ClustersIterator, class OutputIterator>
    OutputIterator
    T_Cluster_engine_k_means<GeometricKernel, Distance>::
    get_centers_of_mass(PointsIterator p_begin, PointsIterator p_end, ClustersIterator c_begin, ClustersIterator c_end, OutputIterator out)const
    {
      std::set<std::size_t> indices(c_begin, c_end);
      std::vector<Center_of_mass> centers(indices.size(), p_begin->dimension());
      
      std::vector<std::size_t> p2c_map(c_begin, c_end);
      std::size_t i = 0;
      for(PointsIterator jt = p_begin; jt != p_end; jt++, i++)
	centers[p2c_map[i]].add_next(*jt);
      
      for(std::size_t i = 0; i < centers.size(); i++)
	*out = centers[i].get_next();
	
      return out;
    }

    // Write clusters and centers to files
    template <class GeometricKernel, class Distance>
    template <class InputIterator>
    std::ostream&
    T_Cluster_engine_k_means<GeometricKernel, Distance>::
    dump_clusters(InputIterator begin, InputIterator end, std::ostream& out)const
    {
      std::size_t i = 0;
      for(InputIterator it = begin; it != end; it++, i++)
	out << *it << std::endl;

      return out;
    }

    template <class GeometricKernel, class Distance>
    template <class InputIterator>
    std::ostream&
    T_Cluster_engine_k_means<GeometricKernel, Distance>::
    dump_centers(InputIterator begin, InputIterator end, std::ostream& out)const
    {
      for(InputIterator it = begin; it != end; it++)
	out << it->get() << std::endl;
      return out;
    }

  }//end namespace GT
  
}//end namespace SBL

#endif
