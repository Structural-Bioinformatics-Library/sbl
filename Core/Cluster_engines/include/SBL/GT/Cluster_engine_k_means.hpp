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
// Contact       : sbl-contact@inria.fr
//
//
#ifndef _SBL_GT_CLUSTER_ENGINE_K_MEANS_HPP_
#define _SBL_GT_CLUSTER_ENGINE_K_MEANS_HPP_


/**
   \file Cluster_engine_k_means.hpp
   \brief K means algorithm with different initialization methods.
   \author Frederic Cazals, Tom Dreyfus, Guillaume Carriere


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

#include <boost/format.hpp>

#include <SBL/GT/Seed_selectors.hpp>
#include <SBL/GT/Seed_reselectors.hpp>
#include <SBL/Models/Point_adaptor.hpp>
#include <fstream>
#include <SBL/GT/Cluster_engine_k_means_center_of_mass.hpp>

namespace SBL
{
  namespace GT
  {
    template <class KMTraits>  class T_Cluster_engine_k_means;
    class K_means_scores;

/**
   \sbl_add_package_internal_class{Cluster_engines, K_means_scores, Various scores for K_means,

    \details 
    This class stores various scores computed for a K_means clustering including (i) the usual cost\, 
    (ii) the averate ratio of distances to the first two nearest neighbors\, and (iii) a BIC score.
    }
*/

// Generic template to write one pair as XML
template <typename T>
void write_xml_tag(std::ofstream& out, const std::pair<std::string, T>& p) {
    //out << "  <pair>\n";
    //out << "    <name>" << p.first << "</name>\n";
    //out << "    <value>" << p.second << "</value>\n";
    //out << "  </pair>\n";
    // <cost_ave>0</cost_ave>
    out << "<" << p.first << ">" << p.second << "</" << p.first << ">\n";
}

    class K_means_scores
    {
      protected:
      unsigned m_k;
      double m_cost_ave;
      double m_dist_ratio_d1_d2;
      double m_BIC;
      std::size_t m_num_empty_clusters;

      public:
      K_means_scores() : m_k(0), m_cost_ave(0.), m_dist_ratio_d1_d2(0.), m_BIC(0.), m_num_empty_clusters(0) {}
      K_means_scores(unsigned k, double cost_ave, double dist_ratio, double BIC, std::size_t nb_empty) : m_k(k),m_cost_ave(cost_ave),m_dist_ratio_d1_d2(dist_ratio), m_BIC(BIC), m_num_empty_clusters(nb_empty) {}

      unsigned get_k() const { return m_k;}
      double get_stdev() const { return m_cost_ave;} // was: m_stdev;
      double get_cost_ave() const{return m_cost_ave;}
      double get_dist_ratio_d1_d2() const { return m_dist_ratio_d1_d2;}
      double get_BIC() const { return m_BIC;}
      std::size_t get_num_empty_clusters() const {return m_num_empty_clusters;}
      std::string get_string() const{
	return  (boost::format("k:%d cost_ave:%.6f dist_ratio_d1_d2:%.6f num_empty_clusters:%d\n") %    
		    this->get_k() % this->get_cost_ave() % this->get_dist_ratio_d1_d2() % get_num_empty_clusters()).str();
      }
      
      std::pair<std::string, unsigned> get_pair_k() const{return std::make_pair("k", m_k);}
      std::pair<std::string,double> get_pair_cost_ave() const{return std::make_pair("cost_ave", m_cost_ave);}
      std::pair<std::string,double> get_pair_dist_ratio() const{ return std::make_pair("dist_ratio_d1_d2", m_dist_ratio_d1_d2);}
      std::pair<std::string,std::size_t> get_pair_num_empty_clusters() const{return std::make_pair("num_empty_clusters", m_num_empty_clusters);}
    };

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
      Likewise, m_point_NN2_index retains the second NN of each data point.

      Complexity-wise\, the assignment of points to centers is made in
      a linear pass. we do not use a search DS since the centers only
      "live" one iteration.

       \tparam PointType Representation of a point.
       \tparam VectorType Representation of a vector.
       \tparam Cost Compute the cost between two points, typically a distance.

       }
    */
    // template <class PointType, class VectorType, class Cost, class CenterOfMass>
    template <class KMTraits>
    class T_Cluster_engine_k_means
    {
      //Types
    public:
      typedef typename KMTraits::Point_type                   Point;
      typedef typename KMTraits::Vector_type                  Vector;
      typedef typename KMTraits::Cost             Cost;
      typedef typename KMTraits::Center_of_mass               Center_of_mass;

      typedef double                              FT;

      typedef SBL::GT::T_Seed_selector_minimax<Point, Vector, Cost>   Selector_minimax;
      typedef SBL::GT::T_Seed_selector_k_means_plus_plus<Point, Vector, Cost> Selector_plus_plus;
      typedef SBL::GT::T_Seed_selector_random<Point, Vector>              Selector_random;

      typedef SBL::GT::T_com_inertia_calculator<Point, Vector, Cost, Center_of_mass> Com_inertia_calculator;
      typedef SBL::GT::T_seed_inertia_calculator<Point, Vector, Cost> Seed_inertia_calculator;

      typedef SBL::GT::T_Seed_reselector<Point, Vector, Cost, Seed_inertia_calculator>   Reselector;
      typedef SBL::GT::T_Seed_reselector<Point, Vector, Cost, Com_inertia_calculator>   Reselector_com_inertia;
       
      typedef T_Cluster_engine_k_means<KMTraits> Self;

      //! \name Attributes
      //! @{

    private:

      static unsigned s_iter_max;          //! Maximal number of iterations
      static unsigned s_k;                 //! Number of clusters
      static int s_seed;                   //! If non-negative, seed for random generators
      static std::string s_selector_mode;  //! Type of selector
      static unsigned s_n_local_trials;    //! Number of trials in greedy seedings
      static std::string s_outfile;
      static bool s_verbose;

      // The following DS are updated in function assign_points_to_centers()
      // vectors used to store the index of the first and second NN
      std::vector<Center_of_mass> m_centers;
      std::vector<std::size_t> m_point_NN1_index;
      std::vector<std::size_t> m_point_NN2_index;
      std::vector<FT> m_point_cost_to_NN1; // distance or squared distance from function Cost()
      std::vector<FT> m_point_cost_to_NN2;
      
      std::vector<std::size_t> m_cluster_size;
      std::size_t m_num_changes, m_num_empty_clusters;

      std::size_t m_dim = 0; // number of dimensions of the data points
      std::size_t m_nb_data_points = 0; // number of data points

      double init_time = 0.0;
      double total_time = 0.0;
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
	  static inline void set_verbose(bool b){ Self::s_verbose = b;}

      //! @}
      //! \name Internal Methods
      //! @{

    private:

      // Returns true if NN1 changes 
      inline bool assign_point_to_center(const Point& p, std::size_t pt_index);

      // Assign all points to centers, and return the num of points whose center changed
      template <class InputIterator>
      void assign_points_to_centers(std::size_t iteration_index, InputIterator begin, InputIterator end);

    public:

      template <class InputIterator>
      K_means_scores get_clustering_scores(InputIterator begin, InputIterator end) const;
 
      //! @}
      //! \name Print
      //! @{

    public:


      // Write clusters and centers to files
      template <class InputIterator>                                                                                
      std::ostream& dump_clusters(InputIterator begin, InputIterator end, std::ostream& out)const;           
      
      std::ostream& dump_centers(std::ostream& out)const;
      void dump_centers(std::string cfname)const;
      
      template <class InputIterator>
      void dump_input_points(InputIterator begin, InputIterator end)const;

      template <class PointsIterator>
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
// Implementation
//i===============================================================================
template <class KMTraits> unsigned T_Cluster_engine_k_means<KMTraits>::s_iter_max = 10;
template <class KMTraits> unsigned T_Cluster_engine_k_means<KMTraits>::s_k = 0;
template <class KMTraits> int      T_Cluster_engine_k_means<KMTraits>::s_seed = -1;
template <class KMTraits> bool     T_Cluster_engine_k_means<KMTraits>::s_verbose = false;
template <class KMTraits> unsigned T_Cluster_engine_k_means<KMTraits>::s_n_local_trials = 0;


template <class KMTraits>
std::string     T_Cluster_engine_k_means<KMTraits>::s_selector_mode = "random";

template <class KMTraits>
std::string     T_Cluster_engine_k_means<KMTraits>::s_outfile = "times.txt";

    // Constructor; also runs the calculation
    template <class KMTraits>
    T_Cluster_engine_k_means<KMTraits>::
    T_Cluster_engine_k_means(void) {}

    // Constructor; also runs the calculation
    template <class KMTraits>
    template <class InputIterator, class OutputIterator>
    OutputIterator
    T_Cluster_engine_k_means<KMTraits>::
    operator()(InputIterator begin, InputIterator end, OutputIterator out)
    {
      // dump_input_points(begin, end); // debug
      
      m_dim = SBL::Models::get_dimension(*begin);
      m_nb_data_points = std::distance(begin, end);
      assert(m_nb_data_points >= Self::s_k);
      
      std::size_t n_local_trials = s_n_local_trials == 0 ? round(2 + log(Self::s_k)) : s_n_local_trials; 

      // prepare the vectors to store the indices of the first and second NN of each data  point
      m_point_NN1_index.resize(m_nb_data_points, 0);
      m_point_NN2_index.resize(m_nb_data_points, 0);
      m_point_cost_to_NN1.resize(m_nb_data_points, std::numeric_limits<FT>::max());
      m_point_cost_to_NN2.resize(m_nb_data_points, std::numeric_limits<FT>::max());
      const auto start_timestamp = std::chrono::high_resolution_clock::now();

      // random selector
      if(Self::s_selector_mode.compare("random") == 0){
	  if(Self::s_seed < 0)
	    {Selector_random select; select(Self::s_k, begin, end, std::back_inserter(m_centers));}
	  else
	    {Selector_random select(Self::s_seed); select(Self::s_k, begin, end, std::back_inserter(m_centers));}
	}
      // pluplus selector
      else if(Self::s_selector_mode.compare("plusplus") == 0){
	  if(Self::s_seed < 0)
	    {Selector_plus_plus select; select(Self::s_k, begin, end, std::back_inserter(m_centers), 1);}
	  else
	    {Selector_plus_plus select(Self::s_seed); select(Self::s_k, begin, end, std::back_inserter(m_centers), 1);}
	}
      // minimax selector
      else if(Self::s_selector_mode.compare("minimax") == 0){
	  if(Self::s_seed < 0)
	    {Selector_minimax select; select(Self::s_k, begin, end, std::back_inserter(m_centers));}
	  else
	    {Selector_minimax select(Self::s_seed); select(Self::s_k, begin, end, std::back_inserter(m_centers));}
	}
      // EGD selector
      else if(Self::s_selector_mode.compare("EGD") == 0){
	  if(Self::s_seed < 0)
	    {Selector_plus_plus select; select(Self::s_k, begin, end, std::back_inserter(m_centers), n_local_trials);}
	  else
	    {Selector_plus_plus select(Self::s_seed); select(Self::s_k, begin, end, std::back_inserter(m_centers), n_local_trials);}
	}
       // EGD-EGD selector
      else if(Self::s_selector_mode.compare("EGD-EGD") == 0){
        Selector_plus_plus select = Self::s_seed < 0 ? Selector_plus_plus() : Selector_plus_plus(Self::s_seed);
        Reselector reselect = Self::s_seed < 0 ? Reselector() : Reselector(Self::s_seed);
   
        std::vector<Point> centers;

        select(Self::s_k, begin, end, std::back_inserter(centers), n_local_trials);
        reselect(Self::s_k, begin, end, centers.begin(), n_local_trials);
        std::copy(centers.begin(), centers.end(), std::back_inserter(m_centers));
    
  }
      // EGD-EGC selector
      else if(Self::s_selector_mode.compare("EGD-EGC") == 0){
        Selector_plus_plus select = Self::s_seed < 0 ? Selector_plus_plus() : Selector_plus_plus(Self::s_seed);
        Reselector_com_inertia reselect = Self::s_seed < 0 ? Reselector_com_inertia() : Reselector_com_inertia(Self::s_seed);
   
        // We have to accumulate first pass centers in a vector of point type (instead of centers of mass type)
        // because the reselector expects a vector of points as argument for first pass seeds
        std::vector<Point> centers;

        select(Self::s_k, begin, end, std::back_inserter(centers), n_local_trials);
        reselect(Self::s_k, begin, end, centers.begin(), n_local_trials);
        std::copy(centers.begin(), centers.end(), std::back_inserter(m_centers));
    
  }

      const auto init_timestamp = std::chrono::high_resolution_clock::now();

      // iterate until convergence (assignment of points to centers is stable), or num iter reached
      std::size_t num_iters = 0;

      // NB: each iteration updates the centers
      // this->dump_centers("debug-kmeans-centers.txt");
      this->assign_points_to_centers(num_iters, begin, end); // , centers);
      num_iters++;

      while(0 < m_num_changes && num_iters < Self::s_iter_max){
	  this->assign_points_to_centers(num_iters, begin, end);// , centers);
	  num_iters++;
      }
      const auto end_timestamp = std::chrono::high_resolution_clock::now();

      init_time = std::chrono::duration<double, std::micro>(init_timestamp - start_timestamp).count() * 1e-6;
      total_time = std::chrono::duration<double, std::micro>(end_timestamp - start_timestamp).count() * 1e-6;

      return std::copy(m_point_NN1_index.begin(), m_point_NN1_index.end(), out);
    }

    // Return the indices of the first 2 NN
    template <class KMTraits>
    bool T_Cluster_engine_k_means<KMTraits>::
    assign_point_to_center(const Point& p,  std::size_t pt_index)
    {
      FT d = 0;
      bool NN1_change = false;
      
      // linear scan over centers: find the nearest center for the current point
      for(std::size_t ci = 0 ; ci < m_centers.size(); ci++){
	d = Cost()(p, m_centers[ci].get());
	
	// update NN1 and NN2 if needed
	if (d < m_point_cost_to_NN1[pt_index]){
	    // update NN2: former NN1 becomes NN2
	    m_point_cost_to_NN2[pt_index] = m_point_cost_to_NN1[pt_index];
	    m_point_NN2_index[pt_index]     = m_point_NN1_index[pt_index];
	    // update NN1
	    m_point_cost_to_NN1[pt_index] = d;
	    m_point_NN1_index[pt_index] = ci;
	    NN1_change = true;
	  }
	// NN1 does not change, but NN2 may
	else if (d < m_point_cost_to_NN2[pt_index]){
	  m_point_cost_to_NN2[pt_index] = d;
	  m_point_NN2_index[pt_index] = pt_index;
	}
      }
      
      // add point to that center
      m_centers[ m_point_NN1_index[pt_index] ].add_next(p);
      return NN1_change;
    }

    // Assign all points to centers, and return the num of points whose center changed
    // NB: centers are updated
    template <class KMTraits>
    template <class InputIterator>
    void T_Cluster_engine_k_means<KMTraits>::
    assign_points_to_centers(std::size_t iteration_index, InputIterator begin, InputIterator end)
    {
      // To count the size of clusters. NB: resize() sets new values only when extending
      if (iteration_index == 0)	m_cluster_size.resize(Self::s_k, 0);
      else		        std::fill(m_cluster_size.begin(), m_cluster_size.end(), 0);
      
      // Reset costs to NN1 and NN2 for each data point
      std::fill(m_point_cost_to_NN1.begin(), m_point_cost_to_NN1.end(), std::numeric_limits<FT>::max());
      std::fill(m_point_cost_to_NN2.begin(), m_point_cost_to_NN2.end(), std::numeric_limits<FT>::max());
      
      // To count the num of empty clusters
      m_num_empty_clusters = Self::s_k;

      // For each point, find its center, and store the information
      std::size_t pt_index = 0;
      for(InputIterator it = begin; it != end; it++, pt_index++){
	bool NN1_change = this->assign_point_to_center(*it, pt_index);

	// init step: assign each sample to each center
	// next steps: check if change for that point
	if (iteration_index == 0) m_num_changes++;
	else if (NN1_change) 	  m_num_changes++;

	m_cluster_size[ m_point_NN1_index[pt_index] ]++;
	if (m_cluster_size[ m_point_NN1_index[pt_index] ]==1) 
	  m_num_empty_clusters--; // cluster no empty anymore
      }

      // For each center, update the com
      if(m_num_changes > 0)
	for(std::size_t ci = 0; ci < m_centers.size(); ci++)
	  m_centers[ci] = m_centers[ci].get_next(); // ATT: get_next() resets num_points

      if (Self::s_verbose){
	std::cout << "num points per cluster: ";
	std::for_each(m_cluster_size.cbegin(), m_cluster_size.cend(),
		      [](const size_t& n) { std::cout << n << ' '; });
	std::cout << '\n';
      }
    }

    template <class VecContainer>
    typename VecContainer::value_type get_vec_median(VecContainer& ratios){
      std::size_t n = ratios.size();
      if (n % 2 == 0)
	return (ratios[n/2] + ratios[(n/2)+1])/2.0;
      else
	return ratios[n/2];      
    }

    template <class KMTraits>
    template <class InputIterator>
     K_means_scores T_Cluster_engine_k_means<KMTraits>::
    get_clustering_scores(InputIterator begin, InputIterator end) const{
      
      FT sum = 0;
      std::size_t  pt_index = 0;
      for(InputIterator it = begin; it != end; it++, pt_index++)
	sum += m_point_cost_to_NN1[pt_index];
      
      FT cost_mean =  sum/m_nb_data_points;

      // Median ratio of distances over data points
      std::vector<FT> ratios_d12(m_nb_data_points);
      std::vector<FT> ratios_d21(m_nb_data_points);
      
      pt_index = 0;
      // NB: d1/d2 since d1 may be null -- if a data point coincides with a center
      for(InputIterator it = begin; it != end; it++, pt_index++){
  // ! We assume cost to be a squared distance for this statistic !
	FT d_NN1 = m_point_cost_to_NN1[pt_index];
	FT d_NN2 = m_point_cost_to_NN2[pt_index];
	assert(d_NN1 <= d_NN2);

	// old-score-old: d2/d1: can be infinite
	ratios_d21[pt_index] = d_NN2  / d_NN1;
	// new-score-new: d1/d2: should not be infinite
	ratios_d12[pt_index] =  d_NN1 / d_NN2;
      }
      
      // attention with median calculations for even numbers of values
      // 2/(1/a+1/b)-(a+b)/2 = - (a - b)^2/ (2 a + 2 b)
      std::sort(ratios_d21.begin(),ratios_d21.end());
      std::sort(ratios_d12.begin(),ratios_d12.end());
      
      // FT median_d21 = get_vec_median(ratios_d21);
      FT median_d12 = get_vec_median(ratios_d12);
      //std::cout <<  "medians:" << median_d21 << " " <<  median_d12 << " " << 1/median_d12 << "\n";
      
      // BIC
      double sum_nlogn = 0;
      for (unsigned i = 0; i<Self::s_k; i++)
	if (m_cluster_size[i]>0)
	  sum_nlogn += m_cluster_size[i] * log(m_cluster_size[i]);

      double sum_logn = 0;
      for (unsigned i = 0; i<Self::s_k; i++)
	if (m_cluster_size[i]>0)
	  sum_logn += log(m_cluster_size[i]);

      auto BIC = sum_nlogn - m_dim*m_nb_data_points * log(pow(cost_mean,2)) / 2 - (m_dim+1) * sum_logn /2;
      // we focus on the ratio d1/d2 since d1 can be null
      // return K_means_scores(Self::s_k, cost_mean, 1/median_d12, BIC, m_num_empty_clusters);// 1/median_d12 => median_d12 !!!
      return K_means_scores(Self::s_k, cost_mean, median_d12, BIC, m_num_empty_clusters);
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
    std::ostream&    T_Cluster_engine_k_means<KMTraits>::
    dump_centers(std::ostream& out)const
    {
      for(auto it = m_centers.begin(); it != m_centers.end(); it++){
        auto& point = it->get();
        for (unsigned i=0; i < SBL::Models::get_dimension(point) ; i++){
	        out << point[i] << " ";
        }
        out << "\n";
      }
      return out;
    }

   template <class KMTraits>
   void    T_Cluster_engine_k_means<KMTraits>::
    dump_centers(std::string cfname)const{
     std::ofstream out(cfname.c_str());
     dump_centers(out);
   }

    template <class KMTraits>
    template <class InputIterator>
    void     T_Cluster_engine_k_means<KMTraits>::
    dump_input_points(InputIterator begin, InputIterator end)const
    {
      Eigen::IOFormat CommaInitFmt(Eigen::StreamPrecision, Eigen::DontAlignCols, ", ", ", ", "", "", "", "\n");

      std::ofstream ofile("kmeans-input-points.txt");
      for(InputIterator it = begin; it != end; it++)
	ofile << (*it).format(CommaInitFmt);
      ofile.close();
    }

    template <class KMTraits>
    template <class PointsIterator>
    void
    T_Cluster_engine_k_means<KMTraits>::
    report(PointsIterator p_begin, PointsIterator p_end, const std::string& prefix)const
    {
      std::ofstream out((prefix + "_centers.txt").c_str());
      this->dump_centers(out);
      out.close();

      // NB in _stats.xml, see below
      // std::ofstream out_time;
      // out_time.open(s_outfile);
      // out_time << init_time << std::endl;
      // out_time << total_time << std::endl;
      // out_time.close();

      // dump scores in txt file
      auto scores = this->get_clustering_scores(p_begin, p_end);
      std::ofstream out_txt((prefix + "_scores.txt").c_str());
      out_txt << scores.get_string();
      out_txt.close();
      
      // dump scores in xml file
      std::ofstream out_xml((prefix + "_stats.xml").c_str());
      // out_xml << "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n";
      out_xml << "<pairs>\n";

      write_xml_tag(out_xml, std::make_pair(std::string("init_time"), init_time));
      write_xml_tag(out_xml, std::make_pair(std::string("total_time"), total_time));
      
      write_xml_tag(out_xml, scores.get_pair_k());
      write_xml_tag(out_xml, scores.get_pair_cost_ave());
      write_xml_tag(out_xml, scores.get_pair_dist_ratio());
      write_xml_tag(out_xml, scores.get_pair_num_empty_clusters());
      
      out_xml << "</pairs>\n";      
	
      out_xml.close();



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
	 "Selector for initializing the first centers : random (default), plusplus, minimax, EGD (greedy km++), EGD-EGC")
	("k-means-itermax",
	 boost::program_options::value<unsigned>(&Self::s_iter_max)->default_value(10),
	 "Maximal number of iterations of k-means before stopping")
	("outfile",
	 boost::program_options::value<std::string>(&Self::s_outfile)->default_value("times.txt"),
	 "")
 	("k-means-n-local-trials",
	 boost::program_options::value<unsigned>(&Self::s_n_local_trials)->default_value(0),
	 "Number of local trials to sample candidates in greedy seeding variants, 0 defaults to 2 + log(k)");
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
