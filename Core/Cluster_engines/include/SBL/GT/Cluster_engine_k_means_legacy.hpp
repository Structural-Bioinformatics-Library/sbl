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
#ifndef _SBL_GT_CLUSTER_ENGINE_K_MEANS_LEGACY_HPP_
#define _SBL_GT_CLUSTER_ENGINE_K_MEANS_LEGACY_HPP_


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

    template <class PointType, class VectorType>
    class T_Cluster_engine_k_means_center_of_mass;
    template <class PointType, class VectorType>
    class T_Cluster_engine_k_means_point_selector_random;
    template <class PointType, class VectorType, class Distance>
    class T_Cluster_engine_k_means_point_selector_plus_plus;
    template <class PointType, class VectorType, class Distance>
    class T_Cluster_engine_k_means_point_selector_minimax;
    template <class PointType, class VectorType, class Distance>
    class T_Cluster_engine_k_means;
        
    /**
       \sbl_add_package_internal_class{Cluster_engines, 
       \class T_Cluster_engine_k_means_center_of_mass
       \brief Representation of a center of mass in k-means algorithm.
       \details The representation used for a center. must provide a
       += operation since we accumulate points on a center.
       
       \tparam PointType Representation of a point.

       \tparam VectorType Representation of a vector.

       }
    */
    template <class PointType, class VectorType>
    class T_Cluster_engine_k_means_center_of_mass
    {

      //Types
      
    public:

      typedef T_Cluster_engine_k_means_center_of_mass<PointType, VectorType> Self;

      typedef PointType         Point;

      typedef VectorType        Vector;

      typedef double            FT;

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

       
       \tparam PointType Representation of a point.

       \tparam VectorType Representation of a vector.
       }
    */
    template <class PointType, class VectorType>
    class T_Cluster_engine_k_means_point_selector_random
    {

      //Types
      
    public:

      typedef T_Cluster_engine_k_means_point_selector_random<PointType, VectorType> Self;

      typedef T_Cluster_engine_k_means_center_of_mass<PointType, VectorType>        Center_of_mass;
      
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
    class T_Cluster_engine_k_means_point_selector_plus_plus
    {

      //Types
      
    public:

      typedef T_Cluster_engine_k_means_point_selector_plus_plus<PointType, VectorType, Distance> Self;
      
      typedef T_Cluster_engine_k_means_center_of_mass<PointType, VectorType>                     Center_of_mass;

      typedef double                                                                             FT;

      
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
    class T_Cluster_engine_k_means_point_selector_minimax
    {

      //Types
      
    public:

      typedef T_Cluster_engine_k_means_point_selector_minimax<PointType, VectorType, Distance> Self;
      
      typedef T_Cluster_engine_k_means_center_of_mass<PointType, VectorType>                   Center_of_mass;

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
       
       \tparam PointType Representation of a point.

       \tparam VectorType Representation of a vector.

       \tparam Distance Compute the distance between two points.

       }
    */
    template <class PointType, class VectorType, class Distance>
    class T_Cluster_engine_k_means
    {

      //Types
      
    public:

      typedef T_Cluster_engine_k_means<PointType, VectorType, Distance> Self;
        
      typedef T_Cluster_engine_k_means_center_of_mass<PointType, VectorType>           Center_of_mass;
      
      typedef SBL::GT::T_Cluster_engine_k_means_point_selector_minimax
      <PointType, VectorType, Distance>                                                Selector_minimax;

      typedef SBL::GT::T_Cluster_engine_k_means_point_selector_plus_plus
      <PointType, VectorType, Distance>                                                Selector_plus_plus;
      
      typedef SBL::GT::T_Cluster_engine_k_means_point_selector_random
      <PointType, VectorType>                                                          Selector_random;

      typedef PointType                                                                Point;
 
      typedef double                                                                   FT;
      
      //! \name Attributes
      //! @{

    private:
  
      //! Maximal number of iterations
      static unsigned s_iter_max;
  
      //! Number of clusters
      static unsigned s_k;
  
      //! If non-negative, seed for random generators
      static int s_seed;
  
      //! Type of selector
      static std::string s_selector_mode;
  
      //! @}
      //! \name Constructors
      //! @{

    public:
      
      inline T_Cluster_engine_k_means(void);
      
      //! @}
      //! \name Functor
      //! @{

    public:

      template <class InputIterator, class OutputIterator>
      inline OutputIterator operator()(InputIterator begin, InputIterator end, OutputIterator out);
      
      //! @}
      //! \name Parameters
      //! @{

    public:

      static inline void set_maximal_number_of_iterations(std::size_t max);
      
      static inline void set_k(std::size_t k);
      
      static inline void set_mode(const std::string& mode);
      
      static inline void set_seed(std::size_t seed);
      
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
      
    public:
      
      template <class InputIterator>
      inline FT get_score(InputIterator begin, InputIterator end, const std::vector<Center_of_mass>& centers, const std::vector<std::size_t>& p2c_map)const;
      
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
      
      template <class PointsIterator, class ClustersIterator>
      inline void report(PointsIterator p_begin, PointsIterator p_end, ClustersIterator c_begin, ClustersIterator c_end, const std::string& prefix)const;
      
      //! @}
      //! \name Command line options
      //! @{

    public:

      template <class OptionsDescription>
      static inline void add_options(OptionsDescription& options);
      
      static inline bool check_options(std::string& message);
      
      static inline std::string get_output_prefix(void);
      
      //! @}
      
    };//end class T_Cluster_engine_k_means

    // Implementation

    template <class PointType, class VectorType>
    T_Cluster_engine_k_means_center_of_mass<PointType, VectorType>::
    T_Cluster_engine_k_means_center_of_mass(unsigned d)
      : m_center_of_mass(Point(d, CGAL::ORIGIN)),
	m_next_center_of_mass(Point(d, CGAL::ORIGIN) - Point(d, CGAL::ORIGIN)),
	m_n_next(0)
    {
    }

    template <class PointType, class VectorType>
    T_Cluster_engine_k_means_center_of_mass<PointType, VectorType>::
    T_Cluster_engine_k_means_center_of_mass(const Point& p)
      : m_center_of_mass(p),
	m_next_center_of_mass(Point(p.dimension(), CGAL::ORIGIN) - Point(p.dimension(), CGAL::ORIGIN)),
	m_n_next(0)	
    {
    }

    template <class PointType, class VectorType>
    T_Cluster_engine_k_means_center_of_mass<PointType, VectorType>::
    T_Cluster_engine_k_means_center_of_mass(const Vector& center_of_mass)
      : m_center_of_mass(center_of_mass.dimension(), center_of_mass.cartesian_begin(), center_of_mass.cartesian_end()),
	m_next_center_of_mass(Point(center_of_mass.dimension(), CGAL::ORIGIN) - Point(center_of_mass.dimension(), CGAL::ORIGIN)),
	m_n_next(0)	
    {
    }

    template <class PointType, class VectorType>
    void
    T_Cluster_engine_k_means_center_of_mass<PointType, VectorType>::
    add_next(const Point& p)
    {
      this->m_next_center_of_mass += (p - CGAL::ORIGIN);
      this->m_n_next++;
    }
    
    template <class PointType, class VectorType>
    T_Cluster_engine_k_means_center_of_mass<PointType, VectorType>
    T_Cluster_engine_k_means_center_of_mass<PointType, VectorType>::
    get_next(void)const
    {
      return Self(this->m_next_center_of_mass / FT(this->m_n_next));
    }

    template <class PointType, class VectorType>
    const typename T_Cluster_engine_k_means_center_of_mass<PointType, VectorType>::Point&
    T_Cluster_engine_k_means_center_of_mass<PointType, VectorType>::
    get(void)const
    {
      return this->m_center_of_mass;
    }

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

    template <class PointType, class VectorType, class Distance>
    T_Cluster_engine_k_means_point_selector_plus_plus<PointType, VectorType, Distance>::
    T_Cluster_engine_k_means_point_selector_plus_plus(void)
      : m_ref(),
        m_rd(),
        m_rng(this->m_rd())
    {
    }

    template <class PointType, class VectorType, class Distance>
    T_Cluster_engine_k_means_point_selector_plus_plus<PointType, VectorType, Distance>::
    T_Cluster_engine_k_means_point_selector_plus_plus(int generator)
    :m_ref(generator),
      m_rd(),
      m_rng(generator)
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
   
    template <class PointType, class VectorType, class Distance>
    unsigned
    T_Cluster_engine_k_means<PointType, VectorType, Distance>::s_iter_max = 10;

    template <class PointType, class VectorType, class Distance>
    unsigned
    T_Cluster_engine_k_means<PointType, VectorType, Distance>::s_k = 0;

    template <class PointType, class VectorType, class Distance>
    int
    T_Cluster_engine_k_means<PointType, VectorType, Distance>::s_seed = -1;

    template <class PointType, class VectorType, class Distance>
    std::string
    T_Cluster_engine_k_means<PointType, VectorType, Distance>::s_selector_mode = "random";
    
    // Constructor; also runs the calculation
    template <class PointType, class VectorType, class Distance>
    T_Cluster_engine_k_means<PointType, VectorType, Distance>::
    T_Cluster_engine_k_means(void)
    {
    }
   
    template <class PointType, class VectorType, class Distance>
    void
    T_Cluster_engine_k_means<PointType, VectorType, Distance>::
    set_maximal_number_of_iterations(std::size_t max)
    {
      Self::s_iter_max = max;
    }
   
    template <class PointType, class VectorType, class Distance>
    void
    T_Cluster_engine_k_means<PointType, VectorType, Distance>::      
    set_k(std::size_t k)
    {
      Self::s_k = k;
    }
      
   
    template <class PointType, class VectorType, class Distance>
    void
    T_Cluster_engine_k_means<PointType, VectorType, Distance>::
    set_mode(const std::string& mode)
    {
      Self::s_selector_mode = mode;
    }
         
    template <class PointType, class VectorType, class Distance>
    void
    T_Cluster_engine_k_means<PointType, VectorType, Distance>::
    set_seed(std::size_t seed)
    {
      Self::s_seed = seed;
    }

    // Constructor; also runs the calculation
    template <class PointType, class VectorType, class Distance>
    template <class InputIterator, class OutputIterator>
    OutputIterator
    T_Cluster_engine_k_means<PointType, VectorType, Distance>::
    operator()(InputIterator begin, InputIterator end, OutputIterator out)
    {
      std::size_t n = std::distance(begin, end);
      assert(!(n < Self::s_k));

      std::vector<Center_of_mass> centers;
      //const auto t_start = std::chrono::high_resolution_clock::now();
      if(Self::s_selector_mode.compare("random") == 0)
	{
	  if(Self::s_seed < 0)
	    {Selector_random select; select(Self::s_k, begin, end, std::back_inserter(centers));}
	  else
	    {Selector_random select(Self::s_seed); select(Self::s_k, begin, end, std::back_inserter(centers));}
	}
      else if(Self::s_selector_mode.compare("plusplus") == 0)
	{
	  if(Self::s_seed < 0)
	    {Selector_plus_plus select; select(Self::s_k, begin, end, std::back_inserter(centers));}
	  else
	    {Selector_plus_plus select(Self::s_seed); select(Self::s_k, begin, end, std::back_inserter(centers));}
	}
      else if(Self::s_selector_mode.compare("minimax") == 0)
	{
	  if(Self::s_seed < 0)
	    {Selector_minimax select; select(Self::s_k, begin, end, std::back_inserter(centers));}
	  else
	    {Selector_minimax select(Self::s_seed); select(Self::s_k, begin, end, std::back_inserter(centers));}
	}
      //const auto t_mid = std::chrono::high_resolution_clock::now();

      std::vector<std::size_t> p2c_map(n, 0);// index of the center (in centers) grabbing each point
      // iterate until convergence (assignment of points to centers is stable), or num iter reached
      std::size_t num_iters = 0;
      std::size_t num_changes = 0;

      num_changes = this->assign_points_to_centers(num_iters, begin, end, centers, p2c_map);
      num_iters++;
      
      while(0 < num_changes && num_iters < Self::s_iter_max)
	{
	  num_changes = this->assign_points_to_centers(num_iters, begin, end, centers, p2c_map);
	  num_iters++;
	}
      /*const auto t_end = std::chrono::high_resolution_clock::now();
      
      const std::chrono::duration<double> init = t_mid - t_start;
      const std::chrono::duration<double> total = t_end - t_start;
      
      std::ofstream outfile;
      outfile.open ("ratios.csv", std::ios::out | std::ios::app);
      outfile << (init / total) << ' ';
      outfile.close();
      */
      return std::copy(p2c_map.begin(), p2c_map.end(), out);

    }

    // Return the index--in the vector centers--of the center grabbing point p
    template <class PointType, class VectorType, class Distance>
    std::size_t T_Cluster_engine_k_means<PointType, VectorType, Distance>::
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
    template <class PointType, class VectorType, class Distance>
    template <class InputIterator>
    std::size_t T_Cluster_engine_k_means<PointType, VectorType, Distance>::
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
    template <class PointType, class VectorType, class Distance>
    template <class InputIterator>
    typename T_Cluster_engine_k_means<PointType, VectorType, Distance>::FT
    T_Cluster_engine_k_means<PointType, VectorType, Distance>::
    get_score(InputIterator begin, InputIterator end, const std::vector<Center_of_mass>& centers, const std::vector<std::size_t>& p2c_map)const
    {
      FT sum = 0;
      std::size_t i = 0;
      for(InputIterator it = begin; it != end; it++, i++)
	sum += Distance()(*it, centers[p2c_map[i]].get());
      return sum;
    }
    
    template <class PointType, class VectorType, class Distance>
    template <class PointsIterator, class ClustersIterator, class OutputIterator>
    OutputIterator
    T_Cluster_engine_k_means<PointType, VectorType, Distance>::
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
    template <class PointType, class VectorType, class Distance>
    template <class InputIterator>
    std::ostream&
    T_Cluster_engine_k_means<PointType, VectorType, Distance>::
    dump_clusters(InputIterator begin, InputIterator end, std::ostream& out)const
    {
      std::size_t i = 0;
      for(InputIterator it = begin; it != end; it++, i++)
	out << *it << std::endl;

      return out;
    }

    template <class PointType, class VectorType, class Distance>
    template <class InputIterator>
    std::ostream&
    T_Cluster_engine_k_means<PointType, VectorType, Distance>::
    dump_centers(InputIterator begin, InputIterator end, std::ostream& out)const
    {
      for(InputIterator it = begin; it != end; it++)
	out << it->get() << std::endl;
      return out;
    }

    template <class PointType, class VectorType, class Distance>
    template <class PointsIterator, class ClustersIterator>
    void
    T_Cluster_engine_k_means<PointType, VectorType, Distance>::
    report(PointsIterator p_begin, PointsIterator p_end, ClustersIterator c_begin, ClustersIterator c_end, const std::string& prefix)const
    {
      std::vector<Center_of_mass> centers;
      this->get_centers_of_mass(p_begin, p_end, c_begin, c_end, std::back_inserter(centers));
      std::ofstream out((prefix + "_centers.txt").c_str());
      this->dump_centers(centers.begin(), centers.end(), out);
      out.close();
    }

    template <class PointType, class VectorType, class Distance>
    template <class OptionsDescription>
    void
    T_Cluster_engine_k_means<PointType, VectorType, Distance>::
    add_options(OptionsDescription& options)
    {
      options.add_options()
	("k-means-k", 
	 boost::program_options::value<unsigned>(&Self::s_k), 
	 "Number of clusters (at least 1)")
	("k-means-rseed", 
	 boost::program_options::value<int>(&Self::s_seed), 
	 "Seed for random engines (default is time)")
	("k-means-selector", 
	 boost::program_options::value<std::string>(&Self::s_selector_mode)->default_value("random"), 
	 "Selector for initializing the first centers : random (default), plusplus or minimax")
	("k-means-itermax", 
	 boost::program_options::value<unsigned>(&Self::s_iter_max)->default_value(10), 
	 "Maximal number of iterations of k-means before stopping");

    }

    template <class PointType, class VectorType, class Distance>
    bool
    T_Cluster_engine_k_means<PointType, VectorType, Distance>::
    check_options(std::string& message)
    {
      std::ostringstream oss;
      if(Self::s_k < 1)
	{
	  oss << "Error : k should be strictely positive but is " << Self::s_k;
	  message = oss.str();
	  return false;
	}
      if(Self::s_iter_max < 1)
	{
	  oss << "Error : maximal number of iterations should be strictely positive but is " << Self::s_iter_max;
	  message = oss.str();
	  return false;
	}
      if(Self::s_selector_mode.compare("random") != 0 &&
	 Self::s_selector_mode.compare("plusplus") != 0 &&
	 Self::s_selector_mode.compare("minimax") != 0)
	{
	  oss << "Error : selectore mode should be random|plusplus|minimax but is " << Self::s_selector_mode;
	  message = oss.str();
	  return false;
	}
      
      return true;
    }

    template <class PointType, class VectorType, class Distance>
    std::string
    T_Cluster_engine_k_means<PointType, VectorType, Distance>::
    get_output_prefix(void)
    {
      std::string prefix = "";
      
      prefix += "_mode_" + Self::s_selector_mode + "_";
      std::ostringstream nb_oss;
      nb_oss << Self::s_iter_max;
      prefix += "_iter_max_" + nb_oss.str() + "_";
      std::ostringstream k_oss;
      k_oss << Self::s_k;
      prefix += "_k_" + k_oss.str() + "_";
      if(Self::s_seed >= 0)
	{
	  std::ostringstream seed_oss;
	  seed_oss << Self::s_seed;
	  prefix += "_seed_" + seed_oss.str() + "_";
	}
	      
      return prefix;
    }


  }//end namespace GT
}//end namespace SBL

#endif
