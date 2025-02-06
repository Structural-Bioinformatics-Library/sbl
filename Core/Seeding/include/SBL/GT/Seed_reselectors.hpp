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

#include <CGAL/Cartesian_d.h>
#include <eigen3/Eigen/Dense>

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
       \tparam Cost Functor implementing cost between points
       \tparam CandidateMetricCalculator Functor to compute metric from set of seeds
       }
    */
    template <class PointType, class VectorType, class Cost, class Candidate_metric_calculator>
    class T_Seed_reselector{
      //Types
      
    public:
      typedef T_Seed_reselector<PointType, VectorType, Cost, Candidate_metric_calculator> Self;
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
    template <class PointType, class VectorType, class Cost, class Candidate_metric_calculator>
    T_Seed_reselector<PointType, VectorType, Cost, Candidate_metric_calculator>::
    T_Seed_reselector(void)
      : m_rd(),
	m_rng(this->m_rd()),
	m_ref()
    {
    }

    template <class PointType, class VectorType, class Cost, class Candidate_metric_calculator>
    T_Seed_reselector<PointType, VectorType, Cost, Candidate_metric_calculator>::
    T_Seed_reselector(int generator)
    : m_rd(),
      m_rng(generator),
      m_ref(generator)
    {
    }

    template <class PointType, class VectorType, class Cost, class Candidate_metric_calculator>
    T_Seed_reselector<PointType, VectorType, Cost, Candidate_metric_calculator>::
    T_Seed_reselector(const Self& other)
    : m_rd(),
      m_rng(other.m_rng),
      m_ref(other.m_ref)
    {
    }

    template <class PointType, class VectorType, class Cost, class Candidate_metric_calculator>
    template <class InputIterator, class ReplaceIterator>
    ReplaceIterator
    T_Seed_reselector<PointType, VectorType, Cost, Candidate_metric_calculator>::
    operator()(std::size_t k, InputIterator begin, InputIterator end, ReplaceIterator seeds, std::size_t n_local_trials)
    {
      // NB: costs are typically assumed to be squared distances 
      // Two is the exponent with which the k-means++ theorem is obtained in Arthur et al, SODA paper
      std::size_t n = std::distance(begin, end);
      std::vector<FT> costs(n, (std::numeric_limits<FT>::max)());
      std::vector<FT> costs_cumulative(n);
      std::vector<int> closest_seed(n, -1);
      std::vector<std::size_t> seed_datapoint_indices;
      Candidate_metric_calculator metric_calculator = Candidate_metric_calculator();
      
      // assign seed positions to datapoint indices based on closest
      for(std::size_t seed_idx = 0; seed_idx < k; seed_idx++){
        ReplaceIterator seed = seeds;
        std::advance(seed, seed_idx);
 
        FT best_cost = (std::numeric_limits<FT>::max)();
        std::size_t closest_point = 0;

        std::size_t j = 0;      
        for(InputIterator it = begin; it != end; it++, j++)
        {
          FT cost = Cost()(*seed, *it);

          // all seeds must be unique
          if (cost < best_cost && std::find(seed_datapoint_indices.begin(), seed_datapoint_indices.end(), j) == seed_datapoint_indices.end()){
            best_cost = cost;
            closest_point = j;
          }
        }

        seed_datapoint_indices.push_back(closest_point);
      }
      
      // reselection of the k seeds
      for(int i = k - 1; i >= 0; i--){
          FT cumulated_costs = 0;
              
          // Compute d2 weighting and closest seeds 
          // The seed to be replaced is excluded from calculation
          std::size_t j = 0;
          for(InputIterator it = begin; it != end; it++, j++)
            {
                              
              FT best_cost = (std::numeric_limits<FT>::max)();
              int best_seed = -1;

              for(std::size_t seed_idx = 0; seed_idx < k; seed_idx++){
                // exclude seed to be replaced
                if (seed_idx == i)
                  continue;

                InputIterator seed = begin;
                std::advance(seed, seed_datapoint_indices[seed_idx]); 

                FT cost = Cost()(*seed, *it);
                if (cost < best_cost){
                  best_cost = cost;
                  best_seed = seed_idx;
                }  
              }

              costs[j] = best_cost;
              closest_seed[j] = best_seed;
            

              cumulated_costs += costs[j];
              costs_cumulative[j] = cumulated_costs;
            }

          // ensure seeds are assigned to themselves
          // guarantees no partition is empty in degenerate cases
          for (std::size_t seed_idx = 0 ; seed_idx < k; seed_idx++){
            if (seed_idx != i)
              closest_seed[seed_datapoint_indices[seed_idx]] = seed_idx;
          }

          // check whether there is a way to select a new center
          FT total_probability = costs_cumulative.back(); // last entry in the vector
          assert(total_probability != 0);
          
          std::uniform_real_distribution<double> dicef(0, total_probability);
          
          // NB: upper_bound():
          // Returns an iterator pointing to the first element in the range [first, last) such that value < element 

          // this can not select end(), since random_ds < total_probability (i.e. costs_cumulative.back())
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
                std::upper_bound(costs_cumulative.begin(),
                    costs_cumulative.end(),
                    dic) -
                costs_cumulative.begin();
              }

              InputIterator candidate = begin;
              std::advance(candidate, candidate_index);
              
              std::vector<int> new_closest_seed;
              new_closest_seed = closest_seed;

              std::vector<std::size_t> new_seed_datapoint_indices;
              new_seed_datapoint_indices = seed_datapoint_indices;

              // replace old seed with new seed
              new_seed_datapoint_indices[i] = candidate_index;
              j = 0; 
              for(InputIterator it = begin; it != end; it++, j++)
              {
                FT new_cost = Cost()(*candidate, *it);
                if(new_cost < costs[j])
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
       \tparam Cost Functor implementing cost between points
       }
    */
    template <class PointType, class VectorType, class Cost>
    struct T_seed_inertia_calculator{

        template <class InputIterator>
        double operator()(InputIterator begin, InputIterator end, std::vector<int> closest_seeds, std::vector<size_t> seeds_indices){
          std::size_t n = std::distance(begin, end);

          double inertia = 0.0;

          int i = 0;
          for(InputIterator it = begin; it != end; it++, i++){
            InputIterator seed = begin;
            std::advance(seed, seeds_indices[closest_seeds[i]]);

            double cost = Cost()(*seed, *it);
            inertia += cost;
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
       \tparam Cost Functor implementing cost between points
       }
    */
    template <class PointType, class VectorType, class Cost>
    struct T_com_inertia_calculator;
    
    template <class Cost>
    struct T_com_inertia_calculator<Eigen::VectorXd, Eigen::VectorXd, Cost> {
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
          double cost = Cost()(centers_of_mass[closest_seeds[i]], *it);
          COM_inertia += cost;
        }
        
        return COM_inertia;
      }
    }; 
      
    template <class Cost>
    struct T_com_inertia_calculator<CGAL::Cartesian_d<double>::Point_d, CGAL::Cartesian_d<double>::Vector_d, Cost> {
      typedef CGAL::Cartesian_d<double>::Point_d         Point;
      typedef CGAL::Cartesian_d<double>::Vector_d        Vector;     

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
          double cost = Cost()(Point(c.dimension(), c.cartesian_begin(), c.cartesian_end()), *it);
          COM_inertia += cost;
        }
        
        return COM_inertia;
      }
    }; 
  }//end namespace GT
  
}//end namespace SBL

#endif
