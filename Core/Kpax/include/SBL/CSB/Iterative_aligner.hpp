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
// Author(s)     : Frédéric Cazals
//                 Tom Dreyfus
//                 Romain Tetley
// Contact       : sbl-contact@inria.fr
//
#ifndef _SBL_CSB_ITERATIVE_ALIGNER_HPP_
#define _SBL_CSB_ITERATIVE_ALIGNER_HPP_

/** \file Iterative_aligner.hpp
    \brief Given two structures, align them using the iterative strategy described in ADDREF  
    \author F. Cazals and T. Dreyfus and R. Tetley
    \details 
    <b>Namespace</b>: None\n

    <b>Dependency level</b>: 0\n

    <b>Dependency list</b>: None\n

    <b>External Dependency list</b> :  None
*/

#ifndef _CGAL_CARTESIAN_D_H_
#define _CGAL_CARTESIAN_D_H_
#include <CGAL/Cartesian_d.h>
#endif

#include <SBL/GT/Point_cloud_rigid_registration_3.hpp>

namespace SBL
{
  namespace CSB
  {

    template <class StructureType, class SeederType, class ScoreComputer>
    class T_Iterative_aligner;

    /**
       \sbl_add_package_main_class{Iterative_aligner, T_Iterative_aligner,

       \details Given two structures, align them using the iterative strategy.
       }
    */

    template <class StructureType, class SeederType, class ScoreComputer>
    class T_Iterative_aligner
    {

    public:

      typedef StructureType                                                    Structure_type;

      typedef ScoreComputer                                                    Score_computer;

      typedef SeederType                                                       Seeder;

      typedef T_Iterative_aligner<Structure_type, Seeder, Score_computer>      Self;

      typedef typename CGAL::Cartesian<double>::Point_3                        Point_3;

      typedef std::pair<int, int>                                              Aligned_pair;

      typedef std::vector<Aligned_pair>                                        Alignment_type;

      typedef double                                                           Score_type;

      typedef std::pair<Score_type, Alignment_type>                            DP_matrix_item;

      typedef std::vector<DP_matrix_item>                                      DP_matrix;

      typedef std::vector<Point_3>                                             Point_cloud;

      typedef SBL::GT::T_Point_cloud_rigid_registration_3<>                    Point_cloud_rigid_registration_3;

      typedef typename Seeder::Seed_type                                       Seed_type;

    private:

      //! The matrix containing the scores for each residue pair
      std::vector<Score_type> m_scores;

      //! The dynamic programming matrix
      DP_matrix m_D;

      //! Final solution is recorded on the fly 
      DP_matrix_item m_optimal_alignment;

      //! First structure as point cloud (for rigid transformations)
      Point_cloud m_point_cloud_1;

      //! Second structure as point cloud (for rigid transformations)
      Point_cloud m_point_cloud_2;

      //! The seeder
      Seeder* m_seeder;

      //! The score outputed by the seeder
      double m_seeder_score;

      //! The number of iterations before reaching a fixed point per seed
      std::vector<unsigned> m_seed_iterations;

      //! The number of repeats
      static unsigned s_num_iterations;

      //! Iterate to a fix point
      static bool s_fixed_point;

    public:

      inline T_Iterative_aligner() {};

    public:

      template <class OutputIterator>
      Score_type operator()(const Structure_type& struct_1, const Structure_type& struct_2, OutputIterator out);

      static inline void add_options(boost::program_options::options_description& options);

      // inline void set_seeder(Seeder seeder) {this->m_seeder = &seeder; }; 

      inline Seeder*& get_seeder() {return this->m_seeder; }; 

      inline double get_seeder_score(void)const {return this->m_seeder_score; };

    private:

      inline void work(const Structure_type& structure_one, const Structure_type& structure_two, const Seed_type& seed);

      inline void perform_DP_step(const Structure_type& struct_1, const Structure_type& struct_2);

      inline bool perform_initial_3D_superposition(const Seed_type& seed);

      inline void perform_3D_superposition(const Alignment_type& alignment);

      //Init structures necessary for later computations (SSE map and point cloud)
      inline void initialize_in_built_structures_1(const Structure_type& structure);

      inline void initialize_in_built_structures_2(const Structure_type& structure);

      inline bool is_fixed_point(const Alignment_type& previous_alignment, const Alignment_type& current_alignment)const;

      inline unsigned find_optimal_index();

      inline void write_statistics()const;

    };//end class T_Iterative_aligner

    template <class StructureType, class Seeder, class ScoreComputer>
    unsigned
    T_Iterative_aligner<StructureType, Seeder, ScoreComputer>::s_num_iterations = 1;

    template <class StructureType, class Seeder, class ScoreComputer>
    bool
    T_Iterative_aligner<StructureType, Seeder, ScoreComputer>::s_fixed_point = false;

    template <class StructureType, class Seeder, class ScoreComputer>
    template <class OutputIterator>
    typename T_Iterative_aligner<StructureType, Seeder, ScoreComputer>::Score_type
    T_Iterative_aligner<StructureType, Seeder, ScoreComputer>::
    operator()(const Structure_type& struct_1, const Structure_type& struct_2, OutputIterator out)
    {
      //INIT
      this->initialize_in_built_structures_1(struct_1);
      this->initialize_in_built_structures_2(struct_2);

      //COMPUTE THE SEEDS AND SEEDER SCORE
      if(this->m_seeder == NULL)
        this->m_seeder = new Seeder();

      this->m_seeder_score = (*this->m_seeder)(struct_1, struct_2);

      std::cout << "Performing iterative alignment with " << this->m_seeder->get_num_seeds() << " seeds..." << std::endl;

      //DO THE DP and FITTING ITERATIONS FOR EACH SEED
      for(typename Seeder::Seed_iterator it = this->m_seeder->seeds_begin();
          it != this->m_seeder->seeds_end();
          it++)
        this->work(struct_1, struct_2, *it);

      Alignment_type alignment = this->m_optimal_alignment.second;

      double score = this->m_optimal_alignment.first;
      //put in output iterator
      for(typename Alignment_type::iterator it = alignment.begin();
          it != alignment.end();
          it++)
        *out = std::make_pair(it->first, it->second);

      //XRT: THIS WILL BE REPLACED BY A PROPER SERIALIZATION OR SOMETHING
      this->write_statistics();

      //return the score
      return score;
    };

    template <class StructureType, class Seeder, class ScoreComputer>
    void
    T_Iterative_aligner<StructureType, Seeder, ScoreComputer>::
    add_options(boost::program_options::options_description& options)
    {
      Seeder::add_options(options);
      //Score_computer::add_options(options);
      options.add_options()
        ("num-iter", boost::program_options::value<unsigned>(&s_num_iterations)->default_value(1), "Number of bootstrap iterations. ")
        ("fixed-point", boost::program_options::bool_switch(&s_fixed_point)->default_value(false), "Iterate until a fixed point is reached. ");
    };


    template <class StructureType, class Seeder, class ScoreComputer>
    void
    T_Iterative_aligner<StructureType, Seeder, ScoreComputer>::
    initialize_in_built_structures_1(const Structure_type& structure)
    {
      for(typename Structure_type::const_iterator it = structure.begin();
          it != structure.end();
          it++)
          //init the point cloud
          this->m_point_cloud_1.push_back(Point_3(it->x(), it->y(), it->z()));
    };

    template <class StructureType, class Seeder, class ScoreComputer>
    void
    T_Iterative_aligner<StructureType, Seeder, ScoreComputer>::
    initialize_in_built_structures_2(const Structure_type& structure)
    {
      for(typename Structure_type::const_iterator it = structure.begin();
          it != structure.end();
          it++)
        //init the point cloud
        this->m_point_cloud_2.push_back(Point_3(it->x(), it->y(), it->z()));
    };

    template <class StructureType, class Seeder, class ScoreComputer>
    bool
    T_Iterative_aligner<StructureType, Seeder, ScoreComputer>::
    perform_initial_3D_superposition(const Seed_type& seed)
    {
      Point_cloud_rigid_registration_3 weighted_registration, registration;
      std::vector<double> weights;
      Point_cloud cloud_1, cloud_2;
      std::vector<double> registered_points;

      //Get the weights and points for the first registration
      // The seed type contains a pair: 1. Score, 2. Alignment_pair
      for(typename Seed_type::const_iterator it = seed.begin();
          it != seed.end();
          it++)
        {
          weights.push_back(it->first);
          cloud_1.push_back(this->m_point_cloud_1[(it->second).first]);
          cloud_2.push_back(this->m_point_cloud_2[(it->second).second]);
        }

      //perform the first round of structural fitting (with K score as weights)
      weighted_registration.set_weights(weights);
      weighted_registration(cloud_1, cloud_2, std::back_inserter(registered_points));

      //Get the transformed cloud 
      Point_cloud t_cloud_2;
      for(std::size_t i = 0; i < cloud_2.size(); i++)
        t_cloud_2.push_back(Point_3(registered_points[3 * i], registered_points[3 * i + 1], registered_points[3 * i + 2]));

      //after first registration we keep the calphas whose distance is smaller than 7 angstroms
      Point_cloud filtered_cloud_1, filtered_cloud_2;
      for(std::size_t i = 0; i < cloud_1.size(); i++)
        {
          if(CGAL::sqrt(CGAL::squared_distance(cloud_1[i], t_cloud_2[i])) < 7)
            {
              filtered_cloud_1.push_back(cloud_1[i]);
              filtered_cloud_2.push_back(cloud_2[i]);
            }
        }

      //The seed was unfruitful
      if(filtered_cloud_2.empty())
        return false;

      //Get the reference centroid (for the following transformation)
      Point_3 centroid_2 = CGAL::centroid(filtered_cloud_2.begin(), filtered_cloud_2.end());

      //recalculate a registration with the filtered points
      registered_points.clear();
      registration(filtered_cloud_1, filtered_cloud_2, std::back_inserter(registered_points));

      //transform the second point cloud w.r.t that transformation
      registered_points.clear();
      registration.transform(this->m_point_cloud_2, centroid_2, std::back_inserter(registered_points));
      for(std::size_t i = 0; i < this->m_point_cloud_2.size(); i++)
        this->m_point_cloud_2[i] = Point_3(registered_points[3 * i], registered_points[3 * i + 1], registered_points[3 * i + 2]);

      return true;
    };


    template <class StructureType, class Seeder, class ScoreComputer>
    void
    T_Iterative_aligner<StructureType, Seeder, ScoreComputer>::
    perform_DP_step(const Structure_type& struct_1, const Structure_type& struct_2)
    {
      Score_computer scorer;
      unsigned memory_size = std::max(struct_1.size(), struct_2.size());
      //Index 0 represents the case where no residue is taken from the corresponding chain 
     //So in the following we substract one to each index to access residues in the structures
      std::vector<Aligned_pair> template_vector;
      template_vector.reserve(memory_size);
      this->m_D.clear();
      this->m_D.assign((struct_1.size() + 1) * (struct_2.size() + 1), std::make_pair(0, template_vector));
      this->m_scores.assign(struct_1.size() * struct_2.size(), 0);

      for(unsigned i = 1; i < struct_1.size() + 1; i++)
        {
          for(unsigned j = 1; j < struct_2.size() + 1; j++)
            {
              double score = scorer(this->m_point_cloud_1[i-1], this->m_point_cloud_2[j-1]);
              //In the scenario where i and j are matched, the score will be D[i-1, j-1] + score
              // Note that we linearize the matrix so that D[i, j] = D[i * (chain B size) + j]
              double ij_match = this->m_D[(struct_2.size() + 1) * (i - 1) + j - 1].first + score;
              //We add a gap instead of the i-th residue of chain A. The score is then: D[i, j-1]
              double i_gap = this->m_D[(struct_2.size() + 1) * i + j - 1].first;
              //We add a gap instead of the j-th residue of chain B. The score is then: D[i-1, j]
              double j_gap = this->m_D[(struct_2.size() + 1) * (i - 1) + j].first;

              // #ifndef NDEBUG
              // std::cout << i << " " << j << " " << score << " " << CGAL::sqrt(CGAL::squared_distance(this->m_point_cloud_1[i-1], this->m_point_cloud_2[j-1])) << std::endl;
              // #endif

              //update G scores
              this->m_scores[struct_2.size() * (i - 1) + j - 1] = score;

              //first scenario, adding the pair ij is the best solution
              if((ij_match >= i_gap) and (ij_match >= j_gap))
                {
                  //update the score
                  this->m_D[(struct_2.size() + 1) * i + j].first = ij_match;
                  //get the alignment as it stands
                  this->m_D[(struct_2.size() + 1) * i + j].second = this->m_D[(struct_2.size() + 1) * (i - 1) + (j - 1)].second;
                  //update the alignment
                  (this->m_D[(struct_2.size() + 1) * i + j].second).push_back(std::make_pair(i-1, j-1));
                }
              //second scenario, adding a gap on chain A is the best solution
              else if (i_gap >= j_gap)
                {
                  //update the score
                  this->m_D[(struct_2.size() + 1) * i + j].first = i_gap;
                  //get the alignment as it stands
                  this->m_D[(struct_2.size() + 1) * i + j].second = this->m_D[(struct_2.size() + 1) * i + (j - 1)].second;
                }
              //third scenario, adding a gap on chain B is the best solution
              else
                {
                  //update the score
                  this->m_D[(struct_2.size() + 1) * i + j].first = j_gap;
                  //get the alignment as it stands
                  this->m_D[(struct_2.size() + 1) * i + j].second = this->m_D[(struct_2.size() + 1) * (i - 1) + j].second;
                }
            }
        }

    };

    template <class StructureType, class Seeder, class ScoreComputer>
    void
    T_Iterative_aligner<StructureType, Seeder, ScoreComputer>::
    perform_3D_superposition(const Alignment_type& alignment)
    {
      Point_cloud_rigid_registration_3 registration; 
      Point_cloud cloud_1, cloud_2;
      std::vector<double> registered_points;

      //Get the points for the registration
      for(typename Alignment_type::const_iterator it = alignment.begin();
          it != alignment.end();
          it++)
        {
          cloud_1.push_back(this->m_point_cloud_1[it->first]);
          cloud_2.push_back(this->m_point_cloud_2[it->second]);
        }

      registration(cloud_1, cloud_2, std::back_inserter(registered_points));

      //transform the second point cloud w.r.t that transformation
      registered_points.clear();
      Point_3 centroid_2 = CGAL::centroid(cloud_2.begin(), cloud_2.end());
      registration.transform(this->m_point_cloud_2, centroid_2, std::back_inserter(registered_points));
      for(std::size_t i = 0; i < this->m_point_cloud_2.size(); i++)
        this->m_point_cloud_2[i] = Point_3(registered_points[3 * i], registered_points[3 * i + 1], registered_points[3 * i + 2]);
    };

    template <class StructureType, class Seeder, class ScoreComputer>
    bool
    T_Iterative_aligner<StructureType, Seeder, ScoreComputer>::
    is_fixed_point(const Alignment_type& previous_alignment, const Alignment_type& current_alignment)const
    {
      if(previous_alignment.size() != current_alignment.size())
        return false;
      for(std::size_t i = 0; i < previous_alignment.size(); i++)
        if((previous_alignment[i].first != current_alignment[i].first) | (previous_alignment[i].second != current_alignment[i].second))
          return false;

      return true;
    };

    template <class StructureType, class Seeder, class ScoreComputer>
    unsigned
    T_Iterative_aligner<StructureType, Seeder, ScoreComputer>::
    find_optimal_index()
    {
      unsigned opt = 0;
      for(unsigned index = 0; index < this->m_D.size() - 1; index++)
        if(this->m_D[index].first > this->m_D[opt].first)
          opt = index;
      return opt;
    }

    template <class StructureType, class Seeder, class ScoreComputer>
    void
    T_Iterative_aligner<StructureType, Seeder, ScoreComputer>::
    work(const Structure_type& struct_1, const Structure_type& struct_2, const Seed_type& seed)
    {
      //First compute initial 3D superposition 
      // The initial superposition can be weighted (see Dave Ritchie Kpax paper for details)
      if(!this->perform_initial_3D_superposition(seed))
        return;

      //The user has specified that loop should be performed until fixed point
      if(Self::s_fixed_point)
        {
          //To record the number of iterations before a fixed point is reached
          unsigned num_iterations = 1;

          //Perform a first DP step and store the alignment result
          this->perform_DP_step(struct_1, struct_2);
          unsigned opt = this->find_optimal_index();
          Alignment_type previous_alignment = this->m_D[opt].second;

          //Perform the 3d superposition associated to the alignment
          this->perform_3D_superposition(previous_alignment);
          //Compute a new alignment (via DP) after the superposition
          this->perform_DP_step(struct_1, struct_2);
          //find the optimal alignment (with regards to the score)
          opt = this->find_optimal_index();

          bool convergence = true;
          while(!is_fixed_point(previous_alignment, this->m_D[opt].second))
            {
              //The loop is the same as before and is performed until a fixed point is reached...
              previous_alignment = this->m_D[opt].second;
              this->perform_3D_superposition(previous_alignment);
              this->perform_DP_step(struct_1, struct_2);
              opt = this->find_optimal_index();

              #ifndef NDEBUG
              unsigned i = opt / (struct_2.size() + 1);
              unsigned j = opt % (struct_2.size() + 1);
              if(!this->is_fixed_point(this->m_D[opt].second, this->m_D[this->m_D.size() - 1].second))
                {
                  std::cout << i << "/" << (struct_1.size() + 1) << " " <<  j << "/" << (struct_2.size() + 1) << std::endl;
                  std::cout << this->m_D[opt].first << " vs " << this->m_D[this->m_D.size() - 1].first << std::endl;
                  std::cout << this->m_D[opt].second.size() << " " << this->m_D[this->m_D.size() - 1].second.size() << std::endl;
                  // typename Alignment_type::iterator it_one = this->m_D[opt].second
                  //   , it_two;
                }
              #endif

              //We always look for an optimal alignment
              if(this->m_D[opt].first > this->m_optimal_alignment.first)
                this->m_optimal_alignment = this->m_D[opt];
              num_iterations++;

              //... Or after 10 000 iterations
              if(num_iterations > 10000) {convergence = false; break; }
            }
          if(convergence)
            std::cout << "Converged after " << num_iterations << " iterations. " << std::endl;
          else
            std::cout << "No fixed point found after " << num_iterations << " iterations. " << std::endl;
          this->m_seed_iterations.push_back(num_iterations);
        }
      //The user has specified a fixed number of iterations (by default 1)
      else
        {
          //Same as before but for a fixed number of iterations
          Alignment_type alignment;
          //XRT: DEBUG MUST BE REMOVED BEFORE RELEASE
          #ifndef NDEBUG
          std::cout << "Seed" << std::endl;
          #endif
          for(unsigned i = 0; i < this->s_num_iterations; i++)
            {
              this->perform_DP_step(struct_1, struct_2);
              unsigned opt = this->find_optimal_index();
              //XRT: DEBUG MUST BE REMOVED BEFORE RELEASE
              #ifndef NDEBUG
              std::cout << this->is_fixed_point(alignment, this->m_D[opt].second) << " " << this->m_D[opt].first
                        << " " << this->m_optimal_alignment.first << std::endl;
              #endif
              if(this->is_fixed_point(alignment, this->m_D[opt].second))
                break;
              alignment = this->m_D[opt].second;
              if(this->m_D[opt].first > this->m_optimal_alignment.first)
                this->m_optimal_alignment = this->m_D[opt];
              this->perform_3D_superposition(alignment);
            }
        }
    };

    template <class StructureType, class Seeder, class ScoreComputer>
    void
    T_Iterative_aligner<StructureType, Seeder, ScoreComputer>::
    write_statistics() const
    {
      std::ofstream out("iterative_alignment_statistics.txt");
      out << this->m_seed_iterations.size() << " seeds" << std::endl;
      out << "Number of iterations per seed: " << std::endl;
      unsigned no_convergence = 0;
      for(typename std::vector<unsigned>::const_iterator it = this->m_seed_iterations.begin();
          it != this->m_seed_iterations.end();
          it++)
        if(*it >= 10000)
          no_convergence++;
        else
          out << *it << std::endl;
      out << no_convergence << " seeds did not converge" << std::endl;
      out.close();
    };

  }//end namespace CSB
}//end namespace SBL


#endif
