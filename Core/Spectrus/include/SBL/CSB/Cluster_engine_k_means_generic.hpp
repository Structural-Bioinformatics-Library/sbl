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

#ifndef _BOOST_PROGRAM_OPTIONS_HPP_
#define _BOOST_PROGRAM_OPTIONS_HPP_
#include <boost/program_options.hpp>
#endif

#include <SBL/CSB/Cluster_engine_k_means_seed_selectors.hpp>

namespace SBL
{

  namespace GT
  {
    template <class PointType, class VectorType, class Distance, class CenterOfMass>    class T_Cluster_engine_k_means;
    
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

    template <class PointType, class VectorType, class Distance, class CenterOfMass>
    class T_Cluster_engine_k_means
    {

      //Types
      
    public:
      typedef T_Cluster_engine_k_means<PointType, VectorType, Distance, CenterOfMass> Self;
      // now template to also accomodate k-means on Sd
      // typedef T_Cluster_engine_k_means_center_of_mass<PointType, VectorType>           Center_of_mass;
      typedef PointType                                                                Point;
      typedef VectorType                                                               Vector;
      typedef CenterOfMass                                                             Center_of_mass;
      typedef double                                                                   FT;

      typedef SBL::GT::T_Cluster_engine_k_means_point_selector_minimax<PointType, VectorType, Distance>   Selector_minimax;
      typedef SBL::GT::T_Cluster_engine_k_means_point_selector_plus_plus<PointType, VectorType, Distance> Selector_plus_plus;
      typedef SBL::GT::T_Cluster_engine_k_means_point_selector_random<PointType, VectorType>              Selector_random;
      
      //! \name Attributes
      //! @{

    private:
      
      static unsigned s_iter_max;          //! Maximal number of iterations
      static unsigned s_k;                 //! Number of clusters
      static int s_seed;                   //! If non-negative, seed for random generators
      static std::string s_selector_mode;  //! Type of selector
  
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

      static inline void set_maximal_number_of_iterations(std::size_t max) {Self::s_iter_max = max;}
      static inline void set_k(std::size_t k) {Self::s_k = k;}
      static inline void set_mode(const std::string& mode) {Self::s_selector_mode = mode;}
      static inline void set_seed(std::size_t seed) {Self::s_seed = seed;}
      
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


//i===============================================================================
// Implementation: kmeans
//i===============================================================================
template <class PointType, class VectorType, class Distance, class CenterOfMass>
unsigned     T_Cluster_engine_k_means<PointType, VectorType, Distance, CenterOfMass>::s_iter_max = 10;

template <class PointType, class VectorType, class Distance, class CenterOfMass>
unsigned    T_Cluster_engine_k_means<PointType, VectorType, Distance, CenterOfMass>::s_k = 0;

template <class PointType, class VectorType, class Distance, class CenterOfMass>
int    T_Cluster_engine_k_means<PointType, VectorType, Distance, CenterOfMass>::s_seed = -1;

template <class PointType, class VectorType, class Distance, class CenterOfMass>
std::string     T_Cluster_engine_k_means<PointType, VectorType, Distance, CenterOfMass>::s_selector_mode = "random";
    
    // Constructor; also runs the calculation
    template <class PointType, class VectorType, class Distance, class CenterOfMass>
    T_Cluster_engine_k_means<PointType, VectorType, Distance, CenterOfMass>::
    T_Cluster_engine_k_means(void)
    {
    }
   
   
    // Constructor; also runs the calculation
    template <class PointType, class VectorType, class Distance, class CenterOfMass>
    template <class InputIterator, class OutputIterator>
    OutputIterator
    T_Cluster_engine_k_means<PointType, VectorType, Distance, CenterOfMass>::
    operator()(InputIterator begin, InputIterator end, OutputIterator out)
    {
      std::size_t n = std::distance(begin, end);
      assert(!(n < Self::s_k));

      std::vector<Center_of_mass> centers;
      // random selector
      if(Self::s_selector_mode.compare("random") == 0){
	  if(Self::s_seed < 0)
	    {Selector_random select; select(Self::s_k, begin, end, std::back_inserter(centers));}
	  else
	    {Selector_random select(Self::s_seed); select(Self::s_k, begin, end, std::back_inserter(centers));}
	}
      // pluplus selector
      else if(Self::s_selector_mode.compare("plusplus") == 0){
	  if(Self::s_seed < 0)
	    {Selector_plus_plus select; select(Self::s_k, begin, end, std::back_inserter(centers));}
	  else
	    {Selector_plus_plus select(Self::s_seed); select(Self::s_k, begin, end, std::back_inserter(centers));}
	}
      // minimax selectros
      else if(Self::s_selector_mode.compare("minimax") == 0){
	  if(Self::s_seed < 0)
	    {Selector_minimax select; select(Self::s_k, begin, end, std::back_inserter(centers));}
	  else
	    {Selector_minimax select(Self::s_seed); select(Self::s_k, begin, end, std::back_inserter(centers));}
	}

      std::vector<std::size_t> p2c_map(n, 0);// index of the center (in centers) grabbing each point
      // iterate until convergence (assignment of points to centers is stable), or num iter reached
      std::size_t num_iters = 0;
      std::size_t num_changes = 0;

      num_changes = this->assign_points_to_centers(num_iters, begin, end, centers, p2c_map);
      num_iters++;
      
      while(0 < num_changes && num_iters < Self::s_iter_max){
	  num_changes = this->assign_points_to_centers(num_iters, begin, end, centers, p2c_map);
	  num_iters++;
	}

      return std::copy(p2c_map.begin(), p2c_map.end(), out);
    }

    // Return the index--in the vector centers--of the center grabbing point p
    template <class PointType, class VectorType, class Distance, class CenterOfMass>
    std::size_t T_Cluster_engine_k_means<PointType, VectorType, Distance, CenterOfMass>::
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
    template <class PointType, class VectorType, class Distance, class CenterOfMass>
    template <class InputIterator>
    std::size_t T_Cluster_engine_k_means<PointType, VectorType, Distance, CenterOfMass>::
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
    template <class PointType, class VectorType, class Distance, class CenterOfMass>
    template <class InputIterator>
    typename T_Cluster_engine_k_means<PointType, VectorType, Distance, CenterOfMass>::FT
    T_Cluster_engine_k_means<PointType, VectorType, Distance, CenterOfMass>::
    get_score(InputIterator begin, InputIterator end, const std::vector<Center_of_mass>& centers, const std::vector<std::size_t>& p2c_map)const
    {
      FT sum = 0;
      std::size_t i = 0;
      for(InputIterator it = begin; it != end; it++, i++)
	sum += Distance()(*it, centers[p2c_map[i]].get());
      return sum;
    }
    
    template <class PointType, class VectorType, class Distance, class CenterOfMass>
    template <class PointsIterator, class ClustersIterator, class OutputIterator>
    OutputIterator
    T_Cluster_engine_k_means<PointType, VectorType, Distance, CenterOfMass>::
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
    template <class PointType, class VectorType, class Distance, class CenterOfMass>
    template <class InputIterator>
    std::ostream&
    T_Cluster_engine_k_means<PointType, VectorType, Distance, CenterOfMass>::
    dump_clusters(InputIterator begin, InputIterator end, std::ostream& out)const
    {
      std::size_t i = 0;
      for(InputIterator it = begin; it != end; it++, i++)
	out << *it << std::endl;

      return out;
    }

    template <class PointType, class VectorType, class Distance, class CenterOfMass>
    template <class InputIterator>
    std::ostream&
    T_Cluster_engine_k_means<PointType, VectorType, Distance, CenterOfMass>::
    dump_centers(InputIterator begin, InputIterator end, std::ostream& out)const
    {
      for(InputIterator it = begin; it != end; it++)
	out << it->get() << std::endl;
      return out;
    }

    template <class PointType, class VectorType, class Distance, class CenterOfMass>
    template <class PointsIterator, class ClustersIterator>
    void
    T_Cluster_engine_k_means<PointType, VectorType, Distance, CenterOfMass>::
    report(PointsIterator p_begin, PointsIterator p_end, ClustersIterator c_begin, ClustersIterator c_end, const std::string& prefix)const
    {
      std::vector<Center_of_mass> centers;
      this->get_centers_of_mass(p_begin, p_end, c_begin, c_end, std::back_inserter(centers));
      std::ofstream out((prefix + "_centers.txt").c_str());
      this->dump_centers(centers.begin(), centers.end(), out);
      out.close();
    }

    template <class PointType, class VectorType, class Distance, class CenterOfMass>
    template <class OptionsDescription>
    void
    T_Cluster_engine_k_means<PointType, VectorType, Distance, CenterOfMass>::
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

    template <class PointType, class VectorType, class Distance, class CenterOfMass>
    bool
    T_Cluster_engine_k_means<PointType, VectorType, Distance, CenterOfMass>::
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

    template <class PointType, class VectorType, class Distance, class CenterOfMass>
    std::string
    T_Cluster_engine_k_means<PointType, VectorType, Distance, CenterOfMass>::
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
