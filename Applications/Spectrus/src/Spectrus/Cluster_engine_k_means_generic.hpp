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

// xfc move this file
#include "Cluster_engine_k_means_seed_selectors.hpp"

#include <fstream>

namespace SBL
{
  namespace GT
  { 
    template <class KMTraits>  class T_Cluster_engine_k_means;
    class K_means_scores;
    
    /**
       \sbl_add_package_main_class{Cluster_engines, T_Cluster_engine_k_means,
       K-means algorithm,
       
       \details 

       Centers are stored in a vector. At the end of each iteration\,
       each center is replaced by the center of mass of points
       assigned to it. Note that the com is actually computed by
       accumulating the coords of points during the assignment\, with
       proper normalization once all assignments have been done.
       
      The assignment of points to centers is recorded indirectly using the vector 
      m_point_to_NN1_index: its i-th entry is the index of the NN of the i-th data point
      Likewise, m_point_to_NN2_index retains the second NN of each data point.
      
      Complexity-wise\, the assignment of points to centers is made in
      a linear pass. we do not use a search DS since the centers only
      "live" one iteration.
       
       \tparam PointType Representation of a point.
       \tparam VectorType Representation of a vector.
       \tparam Distance Compute the distance between two points.

       }
    */

    class K_means_scores
    {
      protected:
      unsigned m_k;
      double m_stdev;
      double m_dist_ratio;
      double m_BIC;
      std::size_t m_num_empty_clusters;

      public:
      K_means_scores() : m_k(0), m_stdev(0.), m_dist_ratio(0.), m_BIC(0.), m_num_empty_clusters(0) {}
      K_means_scores(unsigned k, double stdev, double dist_ratio, double BIC, std::size_t nb_empty) : m_k(k),m_stdev(stdev),m_dist_ratio(dist_ratio), m_BIC(BIC), m_num_empty_clusters(nb_empty) {}
      
      void set_scores(unsigned ak, double stdev, double distance_ratio, double BIC, std::size_t nb_empty){ m_k=ak; m_stdev = stdev; m_dist_ratio = distance_ratio; m_BIC = BIC; m_num_empty_clusters = nb_empty; }
      
      unsigned get_k() const { return m_k;}
      double get_stdev() const { return m_stdev;}
      double get_dist_ratio() const { return m_dist_ratio;}
      double get_BIC() const { return m_BIC;}
      std::size_t get_num_empty_clusters() const {return m_num_empty_clusters;}
    };


    // template <class PointType, class VectorType, class Distance, class CenterOfMass>
    template <class KMTraits>
    class T_Cluster_engine_k_means
    {
      //Types
    public:
      typedef typename KMTraits::Point_type                   Point;
      typedef typename KMTraits::Vector_type                  Vector;
      typedef typename KMTraits::Distance                     Distance;
      typedef typename KMTraits::Center_of_mass               Center_of_mass;
      typedef typename KMTraits::Center_of_mass_initializer   Center_of_mass_initializer;
      
      typedef double                              FT;
      
      typedef SBL::GT::T_Cluster_engine_k_means_point_selector_minimax<Point, Vector, Distance>   Selector_minimax;
      typedef SBL::GT::T_Cluster_engine_k_means_point_selector_plus_plus<Point, Vector, Distance> Selector_plus_plus;
      typedef SBL::GT::T_Cluster_engine_k_means_point_selector_random<Point, Vector>              Selector_random;
      
      typedef T_Cluster_engine_k_means<KMTraits> Self;      

      //! \name Attributes
      //! @{

    private:
      
      static unsigned s_iter_max;          //! Maximal number of iterations
      static unsigned s_k;                 //! Number of clusters
      static int s_seed;                   //! If non-negative, seed for random generators
      static std::string s_selector_mode;  //! Type of selector
      
      // The following DS are updated in function assign_points_to_centers()
      // vectors used to store the index of the first and second NN
      std::vector<std::size_t> m_point_to_NN1_index;
      std::vector<std::size_t> m_point_to_NN2_index;
      std::vector<std::size_t> m_cluster_size;
      std::size_t m_num_changes, m_num_empty_clusters;
      
      unsigned m_pt_index_debug;// to know which point is being assigned to a center

      std::size_t m_dim = 0; // number of dimensions of the data points
      std::size_t m_nb_data_points = 0; // number of data points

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
      
      // Return the indices of (NN1, NN2) ie indices of the first and second NN of p
      inline std::pair<std::size_t,std::size_t>
      assign_point_to_center(const Point& p, std::vector<Center_of_mass>& centers);
  
      // Assign all points to centers, and return the num of points whose center changed
      template <class InputIterator>
      void assign_points_to_centers(std::size_t iteration_index, InputIterator begin, InputIterator end, std::vector<Center_of_mass>& centers);

      // Compute the main stat: sum of distances of points to their centers
      
    public:
      
      // todo: check these functions
      template <class InputIterator>
      inline FT get_distance_stdev(InputIterator begin, InputIterator end, const std::vector<Center_of_mass>& centers)const;

      template <class InputIterator>
      inline FT get_ave_ratio_distances_NN1_NN2(InputIterator begin, InputIterator end, const std::vector<Center_of_mass>& centers)const;
      template <class InputIterator>
      K_means_scores get_kmeans_scores(InputIterator begin, InputIterator end, const std::vector<Center_of_mass>& centers)const;

      //! @}
      //! \name Print
      //! @{

    public:

      //Get the centers of mass
      //  xfc: reuse indices in m_point_to_NN1_index instead of 
      // class ClustersIterator,
      // ClustersIterator c_begin, ClustersIterator c_end, 
      template <class PointsIterator,  class OutputIterator>
      inline OutputIterator get_centers_of_mass(PointsIterator p_begin, PointsIterator p_end, OutputIterator out)const;

      // Write clusters and centers to files
      template <class InputIterator>
      inline std::ostream& dump_clusters(InputIterator begin, InputIterator end, std::ostream& out)const;
      
      template <class InputIterator>
      inline std::ostream& dump_centers(InputIterator begin, InputIterator end, std::ostream& out)const;
      
      template <class InputIterator>
      inline std::ostream& dump_input_points(InputIterator begin, InputIterator end, std::ostream& out)const;
      
      template <class PointsIterator, class ClustersIterator>
      // ClustersIterator c_begin, ClustersIterator c_end, 
      inline void report(PointsIterator p_begin, PointsIterator p_end, 
			 const std::string& prefix) const;
      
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
template <class KMTraits>
unsigned     T_Cluster_engine_k_means<KMTraits>::s_iter_max = 10;

template <class KMTraits>
unsigned    T_Cluster_engine_k_means<KMTraits>::s_k = 0;

template <class KMTraits>
int    T_Cluster_engine_k_means<KMTraits>::s_seed = -1;

template <class KMTraits>
std::string     T_Cluster_engine_k_means<KMTraits>::s_selector_mode = "random";
    
    // Constructor; also runs the calculation
    template <class KMTraits>
    T_Cluster_engine_k_means<KMTraits>::
    T_Cluster_engine_k_means(void)
    {
    }
   
   
    // Constructor; also runs the calculation
    template <class KMTraits>
    template <class InputIterator, class OutputIterator>
    OutputIterator
    T_Cluster_engine_k_means<KMTraits>::
    operator()(InputIterator begin, InputIterator end, OutputIterator out)
    {
      m_dim = begin->rows();
      m_nb_data_points = std::distance(begin, end);
      assert(m_nb_data_points >= Self::s_k);
      
      // prepare the vectors to store the indices of the first and second NN of each data  point
      m_point_to_NN1_index.resize(m_nb_data_points, 0);
      m_point_to_NN2_index.resize(m_nb_data_points, 0);
      
      std::vector<Center_of_mass> centers; // todo xfc: make centers a data members to avoid recomputing at the end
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


      // iterate until convergence (assignment of points to centers is stable), or num iter reached
      std::size_t num_iters = 0;
      
      // NB: each iteration updates the centers
      this->assign_points_to_centers(num_iters, begin, end, centers);
      num_iters++;
      
      while(0 < m_num_changes && num_iters < Self::s_iter_max){
	  this->assign_points_to_centers(num_iters, begin, end, centers);
	  num_iters++;
      }
      
      return std::copy(m_point_to_NN1_index.begin(), m_point_to_NN1_index.end(), out);
    }

    // Return the indices of the first 2 NN
    template <class KMTraits>
    std::pair<std::size_t,std::size_t> T_Cluster_engine_k_means<KMTraits>::
    assign_point_to_center(const Point& p, std::vector<Center_of_mass>& centers)
    {
      FT d = 0;
      FT dmin_NN1 = std::numeric_limits<double>::max();
      FT dmin_NN2 = std::numeric_limits<double>::max();
      
      std::size_t dmin_NN1_index = 0; // first NN
      std::size_t dmin_NN2_index = 0; // second NN
      
      // linear scan: find nearest center
      for(std::size_t i = 0 ; i < centers.size(); i++)
	{
	  d = Distance()(p, centers[i].get());
	  // update NN1 and NN2
	  if (d < dmin_NN1){
	    // former NN1 becomes NN2
	    dmin_NN2 = dmin_NN1; dmin_NN2_index = dmin_NN1_index;
	    
	    // update NN1
	    dmin_NN1 = d; dmin_NN1_index = i;
	    }
	  // NN1 does not change, but NN2 may
	  else 	  if (d < dmin_NN2){
	      dmin_NN2 = d;
	      dmin_NN2_index = i;
	    }
	}
      
      // add point to that center
      centers[dmin_NN1_index].add_next(p);
      // std::cerr << boost::format("%d %d;; %d %.6f; %d %.6f\n") % Self::s_k % m_pt_index_debug % dmin_NN1_index % dmin_NN1 % dmin_NN2_index % dmin_NN2;
      return std::make_pair(dmin_NN1_index, dmin_NN2_index); 
    }

    // Assign all points to centers, and return the num of points whose center changed
    // NB: centers are updated
    template <class KMTraits>
    template <class InputIterator>
    void T_Cluster_engine_k_means<KMTraits>::
    assign_points_to_centers(std::size_t iteration_index, InputIterator begin, InputIterator end, std::vector<Center_of_mass>& centers)
    {
      std::size_t i = 0;
      std::size_t n = std::distance(begin, end);
      
      m_num_changes = (iteration_index == 0) ? n : 0;
      m_num_empty_clusters = 0;
      
      // to update the num of points per cluster
      m_cluster_size.resize(Self::s_k, 0); // to count the num of points per cluster
      
      // For each point, find its center, and store the information
      m_pt_index_debug = 0;
      for(InputIterator it = begin; it != end; it++, i++){
	auto NN12 = this->assign_point_to_center(*it, centers); m_pt_index_debug++;
	std::size_t dmin_NN1_index = NN12.first;
	
	// NN2 update
	m_point_to_NN2_index[i] = NN12.second;

	// init step: assign each sample to each center
	// next steps: check if change for that point
	if(iteration_index == 0)
	  m_point_to_NN1_index[i] = dmin_NN1_index;
	else
	  if(dmin_NN1_index != m_point_to_NN1_index[i]){
	    m_point_to_NN1_index[i] = dmin_NN1_index;
	    m_num_changes++;
	  }
      }
      
      // For each center, update the com
      if(m_num_changes > 0){
	std::vector<unsigned> counts(centers.size());
	std::cout << "Size of clusters: ";
	for(std::size_t i = 0; i < centers.size(); i++){
	  m_cluster_size[i]  = centers[i].get_num_points(); 
	  if (m_cluster_size[i]==0) m_num_empty_clusters++;
	  
	  centers[i] = centers[i].get_next(); // ATT: centers[i] updated ... num_points erased
	} 
      }

      // xfc resume here
      std::cout << "num points per cluster: ";
      auto prints = [](const size_t& n) { std::cout << n << ' '; };
      std::for_each(m_cluster_size.cbegin(), m_cluster_size.cend(), prints);
      std::cout << '\n';
      
      //std::cerr << "num chages " << m_num_changes << "\n\n";
    }

    // Compute the main stat: sum of distances of points to their centers
    template <class KMTraits>
    template <class InputIterator>
    typename T_Cluster_engine_k_means<KMTraits>::FT
    T_Cluster_engine_k_means<KMTraits>::
    get_distance_stdev(InputIterator begin, InputIterator end, const std::vector<Center_of_mass>& centers)const
    {
      FT sum = 0;
      std::size_t i = 0;
      for(InputIterator it = begin; it != end; it++, i++)
        sum += pow(Distance()(*it, centers[m_point_to_NN1_index[i]].get()), 2);
      return sqrt(sum/(m_nb_data_points*m_dim));
    }

    // sum of ratios between distances from two clostes centers
    template <class KMTraits>
    template <class InputIterator>
    typename T_Cluster_engine_k_means<KMTraits>::FT
    T_Cluster_engine_k_means<KMTraits>::
    get_ave_ratio_distances_NN1_NN2(InputIterator begin, InputIterator end, const std::vector<Center_of_mass>& centers)const
    {
      
      std::vector<FT> ratios(m_nb_data_points);
      // FT sum = 0;
      std::size_t i = 0;
      FT median = 0;
      for(InputIterator it = begin; it != end; it++, i++)
	      ratios[i] = Distance()(*it, centers[m_point_to_NN2_index[i]].get()) / Distance()(*it, centers[m_point_to_NN1_index[i]].get()); 

      std::sort(ratios.begin(),ratios.end());

      if (m_nb_data_points % 2 == 0){
        median = (ratios[m_nb_data_points/2] + ratios[(m_nb_data_points/2)+1])/2.0;
      }
      else {
        median = ratios[m_nb_data_points/2];
      }
      return median;
    }

    template <class KMTraits>
    template <class InputIterator>
     K_means_scores T_Cluster_engine_k_means<KMTraits>::
    get_kmeans_scores(InputIterator begin, InputIterator end, const std::vector<Center_of_mass>& centers)const{
      auto ave_ratio_distances_NN1_NN2 = get_ave_ratio_distances_NN1_NN2(begin, end, centers);
      auto distance_stdev = get_distance_stdev(begin, end, centers);

      // xfc remove
      /*
      std::vector<unsigned> cluster_size(Self::s_k,0);
      unsigned i = 0;
      for(InputIterator it = begin; it != end; it++, i++)
	      cluster_size[m_point_to_NN1_index[i]]++;
      */
    
      double sum_nlogn = 0;
      for (unsigned i = 0; i<Self::s_k; i++)
	if (m_cluster_size[i]>0)
	  sum_nlogn += m_cluster_size[i] * log(m_cluster_size[i]);
      
      double sum_logn = 0;
      for (unsigned i = 0; i<Self::s_k; i++)
	if (m_cluster_size[i]>0)
	  sum_logn += log(m_cluster_size[i]);
      
      auto BIC = sum_nlogn - m_dim*m_nb_data_points * log(pow(distance_stdev,2)) / 2 - (m_dim+1) * sum_logn /2;
      
      return K_means_scores(Self::s_k, distance_stdev, ave_ratio_distances_NN1_NN2, BIC, m_num_empty_clusters);
    }


    // Empty clusters can happen due to poor initialization
    //https://user.ceng.metu.edu.tr/~tcan/ceng465_f1314/Schedule/KMeansEmpty.html
    template <class KMTraits>
    template <class PointsIterator,  class OutputIterator> // class ClustersIterator,
    OutputIterator     T_Cluster_engine_k_means<KMTraits>::
    get_centers_of_mass(PointsIterator p_begin, PointsIterator p_end, OutputIterator out)const
    {
      // Rmk. c_begin and c_end: iterator on container containing the indices of clusters for all points
      // The set collects indices of all non empty clusters. 
      // Note that the set size may be < Self::n_k if there are empty clusters
      std::set<std::size_t> indices(m_point_to_NN1_index.begin(), m_point_to_NN1_index.end());
      
      // Euclidean case: used to be
      // std::vector<Center_of_mass> centers(indices.size(), p_begin->dimension()); (size, value)???
      
      // Generic case
      // Create a default center of mass with the correct dimension: that of the input points
      // NB: this is  p_begin->dimension()) in the euclidean case
      Center_of_mass_initializer com_ini;
      Point com_default = com_ini(p_begin->rows()); // com has the same dim as the input points
      // NB: one com needed for each cluster, see Rmk above.
      // std::vector<Center_of_mass> centers(indices.size(), com_default); 
      std::vector<Center_of_mass> centers(Self::s_k, com_default); 

      // accumulate all points/vectors in a cluster
      // todo: use m_point_to_NN1_index ... and do not pass c_begin c_end !!!!!
      // std::vector<std::size_t> point_to_NN1_index(c_begin, c_end); // todo attention: why local???
      std::size_t i = 0;
      for(PointsIterator jt = p_begin; jt != p_end; jt++, i++)
	centers[m_point_to_NN1_index[i]].add_next(*jt);
      
      // normalize
      // * euclidean case: /n
      // * Sd case: normalize vector
      for(std::size_t i = 0; i < centers.size(); i++)
	*out = centers[i].get_next();
	
      return out;
    }

    // Write clusters and centers to files
    template <class KMTraits>
    template <class InputIterator>
    std::ostream&
    T_Cluster_engine_k_means<KMTraits>::
    dump_clusters(InputIterator begin, InputIterator end, std::ostream& out)const
    {
      std::size_t i = 0;
      for(InputIterator it = begin; it != end; it++, i++)
	out << *it << std::endl;

      return out;
    }

    template <class KMTraits>
    template <class InputIterator>
    std::ostream&
    T_Cluster_engine_k_means<KMTraits>::
    dump_centers(InputIterator begin, InputIterator end, std::ostream& out)const
    {
      for(InputIterator it = begin; it != end; it++){
        auto& point = it->get();
        for (unsigned i=0; i < point.rows() ; i++){
	        out << point[i] << " ";
        }
        out << "\n";
      }
      return out;
    }

    template <class KMTraits>
    template <class InputIterator>
    std::ostream&
    T_Cluster_engine_k_means<KMTraits>::
    dump_input_points(InputIterator begin, InputIterator end, std::ostream& out)const
    {  
      Eigen::IOFormat CommaInitFmt(Eigen::StreamPrecision, Eigen::DontAlignCols, ", ", ", ", "", "", "", "\n");

      std::ofstream ofile("kmeans-input-points.txt");
      for(InputIterator it = begin; it != end; it++)
	ofile << (*it).format(CommaInitFmt);
      ofile.close();
      return out;
    }

    template <class KMTraits>
    template <class PointsIterator, class ClustersIterator>
    void
    T_Cluster_engine_k_means<KMTraits>::
    // ClustersIterator c_begin, ClustersIterator c_end, 
    report(PointsIterator p_begin, PointsIterator p_end, const std::string& prefix)const
    {
      std::vector<Center_of_mass> centers;
      this->get_centers_of_mass(p_begin, p_end, std::back_inserter(centers));
      std::ofstream out((prefix + "_centers.txt").c_str());
      this->dump_centers(centers.begin(), centers.end(), out);
      out.close();
    }

    template <class KMTraits>
    template <class OptionsDescription>
    void
    T_Cluster_engine_k_means<KMTraits>::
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

    template <class KMTraits>
    bool
    T_Cluster_engine_k_means<KMTraits>::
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

    template <class KMTraits>
    std::string
    T_Cluster_engine_k_means<KMTraits>::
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
