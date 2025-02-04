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
#ifndef _SBL_GT_SEED_RESELECTORS_HPP_
#define _SBL_GT_SEED_RESELECTORS_HPP_

#include <SBL/GT/Point_implementations.hpp>
namespace SBL
{
  namespace GT
  {
    
    /**
       \sbl_add_package_main_class{Seeding, \class T_Seed_reselector,
       Reselect seeds in reverse order using D2 weighting.
       \details 
       Multiple candidates are sampled for each seed and compared using a 
       candidate metric, previous seed included.

       \tparam PointType Representation of a point.
       \tparam VectorType Representation of a vector.
       \tparam Distance Functor implementing distance between points
       \tparam CandidateMetricCalculator Functor to compute metric from set of seeds
       }
    */
    template <class PointType, class VectorType, class Distance, class Candidate_metric_calculator>
    class T_Seed_reselector{
      //Types
      
    public:
      typedef T_Seed_reselector<PointType, VectorType, Distance, Candidate_metric_calculator> Self;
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
      inline T_Seed_reselector(void);
      inline T_Seed_reselector(int generator);
      inline T_Seed_reselector(const Self& other);
      
      //! @}
      //! \name Functor
      //! @{

    public:

      template <class InputIterator, class ReplaceIterator>
      ReplaceIterator operator()(std::size_t k, InputIterator begin, InputIterator end, ReplaceIterator seeds, std::size_t n_local_trials=1);

      //! @}

    };//end class T_Seed_reselector


// Class T_Seed_reselector
//i===============================================================================
    template <class PointType, class VectorType, class Distance, class Candidate_metric_calculator>
    T_Seed_reselector<PointType, VectorType, Distance, Candidate_metric_calculator>::
    T_Seed_reselector(void)
      : m_rd(),
	m_rng(this->m_rd()),
	m_ref()
    {
    }

    template <class PointType, class VectorType, class Distance, class Candidate_metric_calculator>
    T_Seed_reselector<PointType, VectorType, Distance, Candidate_metric_calculator>::
    T_Seed_reselector(int generator)
    : m_rd(),
      m_rng(generator),
      m_ref(generator)
    {
    }

    template <class PointType, class VectorType, class Distance, class Candidate_metric_calculator>
    T_Seed_reselector<PointType, VectorType, Distance, Candidate_metric_calculator>::
    T_Seed_reselector(const Self& other)
    : m_rd(),
      m_rng(other.m_rng),
      m_ref(other.m_ref)
    {
    }

    template <class PointType, class VectorType, class Distance, class Candidate_metric_calculator>
    template <class InputIterator, class ReplaceIterator>
    ReplaceIterator
    T_Seed_reselector<PointType, VectorType, Distance, Candidate_metric_calculator>::
    operator()(std::size_t k, InputIterator begin, InputIterator end, ReplaceIterator seeds, std::size_t n_local_trials)
    {
      // NB: distances are actually squared distances, see new_distance below
      // Two is the exponent with which the k-means++ theorem is obtained in Arthur et al, SODA paper
      std::size_t n = std::distance(begin, end);
      std::vector<FT> distances(n, (std::numeric_limits<FT>::max)());
      std::vector<FT> distances_cumulative(n);
      std::vector<int> closest_seed(n, -1);
      std::vector<std::size_t> seed_datapoint_indices;
      Candidate_metric_calculator metric_calculator = Candidate_metric_calculator();
      
      // assign seed positions to datapoint indices based on closest
      for(std::size_t seed_idx = 0; seed_idx < k; seed_idx++){
        ReplaceIterator seed = seeds;
        std::advance(seed, seed_idx);
 
        FT best_distance = (std::numeric_limits<FT>::max)();
        std::size_t closest_point = 0;

        std::size_t j = 0;      
        for(InputIterator it = begin; it != end; it++, j++)
        {
          FT distance = Distance()(*seed, *it);

          // all seeds must be unique
          if (distance < best_distance && std::find(seed_datapoint_indices.begin(), seed_datapoint_indices.end(), j) == seed_datapoint_indices.end()){
            best_distance = distance;
            closest_point = j;
          }
        }

        seed_datapoint_indices.push_back(closest_point);
      }
      
      // reselection of the k seeds
      for(int i = k - 1; i >= 0; i--){
          FT cumulated_distances = 0;
              
          // Compute d2 weighting and closest seeds 
          // The seed to be replaced is excluded from calculation
          std::size_t j = 0;
          for(InputIterator it = begin; it != end; it++, j++)
            {
                              
              FT best_distance = (std::numeric_limits<FT>::max)();
              int best_seed = -1;

              for(std::size_t seed_idx = 0; seed_idx < k; seed_idx++){
                // exclude seed to be replaced
                if (seed_idx == i)
                  continue;

                InputIterator seed = begin;
                std::advance(seed, seed_datapoint_indices[seed_idx]); 

                FT distance = Distance()(*seed, *it);
                distance = distance * distance;
                if (distance < best_distance){
                  best_distance = distance;
                  best_seed = seed_idx;
                }  
              }

              distances[j] = best_distance;
              closest_seed[j] = best_seed;
            

              cumulated_distances += distances[j];
              distances_cumulative[j] = cumulated_distances;
            }

          // ensure seeds are assigned to themselves
          // guarantees no partition is empty in degenerate cases
          for (std::size_t seed_idx = 0 ; seed_idx < k; seed_idx++){
            if (seed_idx != i)
              closest_seed[seed_datapoint_indices[seed_idx]] = seed_idx;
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
          
          std::size_t best_index;
          FT best_candidate_metric = (std::numeric_limits<FT>::max)();

          for (unsigned t = 0; t < n_local_trials + 1; t++){

              FT dic =dicef(this->m_ref);

              std::size_t candidate_index;
              if (t == 0){
                // start by considering the previous seed in candidates
                candidate_index = seed_datapoint_indices[i];
              }
              else{
              candidate_index =
                std::upper_bound(distances_cumulative.begin(),
                    distances_cumulative.end(),
                    dic) -
                distances_cumulative.begin();
              }

              InputIterator candidate = begin;
              std::advance(candidate, candidate_index);
              
              std::vector<int> new_closest_seed;
              new_closest_seed = closest_seed;

              std::vector<std::size_t> new_seed_datapoint_indices;
              new_seed_datapoint_indices = seed_datapoint_indices;

              // replace old seed with new seed
              new_seed_datapoint_indices[i] = candidate_index;
              // compute d2 distances for new seed
              j = 0; 
              for(InputIterator it = begin; it != end; it++, j++)
              {
                FT new_distance = Distance()(*candidate, *it);
                new_distance = new_distance*new_distance; // NB: plus_plus uses squared distances !!!
                if(new_distance < distances[j])
                  new_closest_seed[j] = i;
              }
    
              // ensure seeds are assigned to themselves
              for (std::size_t seed_idx = 0 ; seed_idx < k; seed_idx++){
                new_closest_seed[new_seed_datapoint_indices[seed_idx]] = seed_idx;
              }

              FT candidate_metric = metric_calculator(begin, end, new_closest_seed, new_seed_datapoint_indices);

              // By convention, the candidate metric is to be minimized
              if (candidate_metric < best_candidate_metric){
                best_candidate_metric = candidate_metric;
                best_index = candidate_index;
              }
          }

          seed_datapoint_indices[i] = best_index;

          InputIterator replacement = begin;
          std::advance(replacement, best_index);
          *seeds = *replacement;
          seeds++;
        }
      return seeds;
    }


    /**
       \sbl_add_package_main_class{Seeding, T_seed_inertia_calculator,
       Candidate metric calculator implementing seed inertia
       \details 
       Computes Sum of Squared Errors from datapoints to their closest seeds

       \tparam PointType Representation of a point.
       \tparam VectorType Representation of a vector.
       \tparam Distance Functor implementing distance between points
       }
    */
    template <class PointType, class VectorType, class Distance>
    struct T_seed_inertia_calculator{

        template <class InputIterator>
        double operator()(InputIterator begin, InputIterator end, std::vector<int> closest_seeds, std::vector<size_t> seeds_indices){
          std::size_t n = std::distance(begin, end);

          double inertia = 0.0;

          int i = 0;
          for(InputIterator it = begin; it != end; it++, i++){
            InputIterator seed = begin;
            std::advance(seed, seeds_indices[closest_seeds[i]]);

            double distance = Distance()(*seed, *it);
            distance = distance * distance;
            inertia += distance;
          }
          
          return inertia;
        }
      }; 

    /**
       \sbl_add_package_main_class{Seeding, T_com_inertia_calculator,
       Candidate metric calculator implementing center of mass inertia
       \details 
       Computes Sum of Squared Errors from datapoints to their closest centers of mass
       Centers of mass are computed from the partitioning induced by seeds
       
       \tparam PointType Representation of a point.
       \tparam VectorType Representation of a vector.
       \tparam Distance Functor implementing distance between points
       }
    */
    template <class PointType, class VectorType, class Distance>
    struct T_com_inertia_calculator;
    
    template <>
    struct T_com_inertia_calculator<Eigen::VectorXd, Eigen::VectorXd, Euclidian_distance> {
      typedef Eigen::VectorXd Point;

      template <class InputIterator>
      double operator()(InputIterator begin, InputIterator end, std::vector<int> closest_seeds, std::vector<size_t> seeds_indices){
        int k = seeds_indices.size();

        double COM_inertia = 0.0;

        std::vector<Point> centers_of_mass(k, Point::Zero((*begin).size()));
        std::vector<int> partition_sizes(k, 0);

        // phi k com calculation
        int i = 0;
        for(InputIterator it = begin; it != end; it++, i++){
          centers_of_mass[closest_seeds[i]] += (*it);
          partition_sizes[closest_seeds[i]] += 1;
        }

        for(int j = 0; j < k; j++)
          centers_of_mass[j] /= partition_sizes[j];
        
        i = 0;
        for(InputIterator it = begin; it != end; it++, i++){
          double distance = Euclidian_distance()(centers_of_mass[closest_seeds[i]], *it);
          distance = distance * distance;
          COM_inertia += distance;
        }
        
        return COM_inertia;
      }
    }; 
      
    template <>
    struct T_com_inertia_calculator<CGAL::Cartesian_d<double>::Point_d, CGAL::Cartesian_d<double>::Vector_d, CGAL::Cartesian_d<double>::Squared_distance_d> {
      typedef CGAL::Cartesian_d<double>::Point_d         Point;
      typedef CGAL::Cartesian_d<double>::Vector_d        Vector;     
      typedef CGAL::Cartesian_d<double>::Squared_distance_d      Distance;

      template <class InputIterator>
      double operator()(InputIterator begin, InputIterator end, std::vector<int> closest_seeds, std::vector<size_t> seeds_indices){
        int k = seeds_indices.size();

        double COM_inertia = 0.0;

        std::vector<Vector> centers_of_mass(k, Point((*begin).dimension(), CGAL::ORIGIN) - Point((*begin).dimension(), CGAL::ORIGIN));
        std::vector<int> partition_sizes(k, 0);

        // phi k com calculation
        int i = 0;
        for(InputIterator it = begin; it != end; it++, i++){
          centers_of_mass[closest_seeds[i]] += (*it) - Point((*it).dimension(), CGAL::ORIGIN);
          partition_sizes[closest_seeds[i]] += 1;
        }

        for(int j = 0; j < k; j++)
          centers_of_mass[j] /= partition_sizes[j];
        
        i = 0;
        for(InputIterator it = begin; it != end; it++, i++){
          Vector c = centers_of_mass[closest_seeds[i]];
          double distance = Distance()(Point(c.dimension(), c.cartesian_begin(), c.cartesian_end()), *it);
          distance = distance * distance;
          COM_inertia += distance;
        }
        
        return COM_inertia;
      }
    }; 
  }//end namespace GT
  
}//end namespace SBL

#endif
