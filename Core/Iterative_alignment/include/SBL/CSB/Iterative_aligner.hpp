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
    \details  This package implements the Kpax algo by Dave Ritche et al,
    see the paper Fast protein structure alignment using {G}aussian overlap scoring paper,
    Bioinformatics, 2012
    <b>Namespace</b>: None\n

    <b>Dependency level</b>: 0\n

    <b>Dependency list</b>: None\n

    <b>External Dependency list</b> :  None
*/

#ifndef _CGAL_CARTESIAN_D_H_
#define _CGAL_CARTESIAN_D_H_
#include <CGAL/Cartesian_d.h>
#endif

#include <iostream>
#include <fstream>

#include <boost/algorithm/string.hpp>
#include <boost/format.hpp>

#include <CGAL/convex_hull_2.h>
#include <SBL/GT/Point_cloud_rigid_registration_3.hpp>

/*
template <class Point_3>
    void dump_points(std::vector<Point_3>& points, std::string ofname){
      std::ofstream ofs;
      ofs.open (ofname);
      
      typename std::vector<Point_3>::iterator itb = points.begin(), ite = points.end();
      for(; itb != ite; itb++){
	ofs << *itb << "\n";
      }
      ofs.close();
    }
*/

namespace SBL
{
  namespace CSB
  {

    template <class StructureType, class SeederType, class ScoreComputer>
    class T_Iterative_aligner;

    /**
       \sbl_add_package_main_class{Iterative_alignment, T_Iterative_aligner,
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
      typedef typename CGAL::Cartesian<double>::Point_2                        Point_2;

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
      Seeder m_seeder;

      //! The score outputed by the seeder
      double m_seeder_score;

      //! The number of iterations before reaching a fixed point per seed
      std::vector<unsigned> m_seed_iterations;

      //! The alignment strings found during the successive iterations associated with a seed
      std::vector<std::string> m_alignment_strings; 

      //! The alignments represented as 2D points (lRMSD, GScore) to compute the Pareto envelope
      std::vector<Point_2> m_score_points;
      
      //! The successive lrmsd obtained during a run with one seed
      std::vector<double> m_lRMSDs;

      //! The maximum number of iterations
      static unsigned s_num_iterations;
      
      //! The max distance between C_alpha carbons: see kpax paper, section 2.6
      static double s_max_Calpha_dist;
    public:

      inline T_Iterative_aligner() {};

    public:

      template <class OutputIterator>
      Score_type operator()(const Structure_type& struct_1, const Structure_type& struct_2, OutputIterator out, unsigned verbose = 0, std::ostream& log = std::cout);

      static inline void add_options(boost::program_options::options_description& options);

      // inline void set_seeder(Seeder seeder) {this->m_seeder = &seeder; }; 

      inline Seeder& get_seeder() {return this->m_seeder; }; 

      inline double get_seeder_score(void)const {return this->m_seeder_score; };

      inline void write_statistics(std::ostream& out_stats, std::ostream& out_scores)const; // called from Alignment_structures_module
      
    private:

      inline void work(const Structure_type& structure_one, const Structure_type& structure_two, const Seed_type& seed, unsigned verbose, std::ostream& out);

      inline void perform_DP_step(const Structure_type& struct_1, const Structure_type& struct_2);

      inline bool perform_initial_3D_superposition(const Seed_type& seed);

      inline void perform_3D_superposition(const Alignment_type& alignment);
      
      inline void check_lRMSDS_monotony(bool& decreasing, unsigned& staircase) const;
      
      inline double compute_current_RMSD(const Alignment_type& alignment);

      //Init structures necessary for later computations (SSE map and point cloud)
      inline void initialize_in_built_structures_1(const Structure_type& structure);

      inline void initialize_in_built_structures_2(const Structure_type& structure);

      inline unsigned find_optimal_index();


      
      // return 0 is alignment is new, or cycle_length+1 if a cycle has been found
      inline unsigned detect_fixed_point(const Alignment_type& alignment);

      inline std::string compute_alignment_string(const Alignment_type& alignment)const;

    };//end class T_Iterative_aligner

    template <class StructureType, class Seeder, class ScoreComputer>
    unsigned
    T_Iterative_aligner<StructureType, Seeder, ScoreComputer>::s_num_iterations = 10000;

    // The max distance between C_alpha carbons: see kpax paper, section 2.6: taken to 7 or 8 Angs.
    template <class StructureType, class Seeder, class ScoreComputer>
    double 
    T_Iterative_aligner<StructureType, Seeder, ScoreComputer>::s_max_Calpha_dist = 7;

    template <class StructureType, class Seeder, class ScoreComputer>
    template <class OutputIterator>
    typename T_Iterative_aligner<StructureType, Seeder, ScoreComputer>::Score_type
    T_Iterative_aligner<StructureType, Seeder, ScoreComputer>::
    operator()(const Structure_type& struct_1, const Structure_type& struct_2, OutputIterator out, unsigned verbose, std::ostream& log)
    {
      //INIT
      this->initialize_in_built_structures_1(struct_1);
      this->initialize_in_built_structures_2(struct_2);

      //COMPUTE THE SEEDS AND SEEDER SCORE
      this->m_seeder_score = (this->m_seeder)(struct_1, struct_2);

      if(verbose > 0)
        log << "\n+++Seeder score: " << this->m_seeder_score << std::endl
            << "+++Performing iterative alignment with " << this->m_seeder.get_num_seeds() << " seeds..." << std::endl;

      //DO THE DP and FITTING ITERATIONS FOR EACH SEED1
      for(typename Seeder::Seed_iterator it = this->m_seeder.seeds_begin(); it != this->m_seeder.seeds_end(); it++){
	if(verbose>0)
	  log << boost::str(boost::format("\n(non id case)Iter %d out of %d with seed of size %d\n") % 
			    (1+std::distance(m_seeder.seeds_begin(),it)) % m_seeder.get_num_seeds() % (*it).size());
        this->work(struct_1, struct_2, *it, verbose, log);
      }
      //CONVEX HULL TEST
      //XRT: THIS WAS REMOVED FOR THE MOMENT
      // std::vector<Point_2> pareto;
      // CGAL::lower_hull_points_2(this->m_score_points.begin(), this->m_score_points.end(), std::back_inserter(pareto));
      // std::cout << "Pareto envelope with " << pareto.size() << " points: " << std::endl;
      // for(typename std::vector<Point_2>::iterator it = pareto.begin();
      //     it != pareto.end();
      //     it++)
      //   std::cout << "(" << it->x() << ", " << it->y() << ")" << std::endl;


      // Final output: 
      // * alignment passed into the ostream      put in output iterator
      // * optimal alignment with pairs of resids obtained from the Alignment_residues

      Alignment_type alignment = this->m_optimal_alignment.second;
      for(typename Alignment_type::iterator it = alignment.begin();  it != alignment.end();     it++)
        {
	  *out = std::make_pair(it->first, it->second);
	  /* moved to Alignment_engine:print_alignment_txt
	  // The previous are indices in the vectors containing the Alignment_residues/units
	  // We retrieve the Alignment residues/units
	  char ch1 = struct_1[it->first].chain_identifier();
	  char ch2 = struct_2[it->second].chain_identifier();
	  unsigned id1 = struct_1[it->first].unit_id(); // residue_sequence_number();
	  unsigned id2 = struct_2[it->second].unit_id(); // residue_sequence_number();
	  out_ali << ch1 << " " << id1 << " " << ch2 << " " << id2 << "\n";
	  } */
	}

      //XRT: THIS WILL BE REPLACED BY A PROPER SERIALIZATION OR SOMETHING
      //std::ofstream out_stats("haha_statistics.txt");
      //std::ofstream out_scores("haha_scores.txt");
      //this->write_statistics(out_stats, out_scores);
      //out_stats.close(); out_scores.close();

      //return the score
      double score = this->m_optimal_alignment.first;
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
        ("num-iter", boost::program_options::value<unsigned>(&s_num_iterations)->default_value(10000), "Maximum number of bootstrap iterations. ");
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
      std::vector<Point_3> registered_points;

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
      //dump_points(cloud_1, "cloud1.txt");
      //dump_points(cloud_2, "cloud2.txt");
      
      weighted_registration.set_weights(weights);
      weighted_registration(cloud_1, cloud_2, std::back_inserter(registered_points));

      //Get the transformed cloud 
      Point_cloud t_cloud_2;
      for(std::size_t i = 0; i < cloud_2.size(); i++)
        t_cloud_2.push_back(registered_points[i]);

      //after first registration we keep the calphas whose distance is smaller than 
      // s_max_Calpha_dist = 7 angstroms in Dave's implementation !?
      Point_cloud filtered_cloud_1, filtered_cloud_2;
      for(std::size_t i = 0; i < cloud_1.size(); i++){
          if(CGAL::sqrt(CGAL::squared_distance(cloud_1[i], t_cloud_2[i])) < s_max_Calpha_dist){
              filtered_cloud_1.push_back(cloud_1[i]);
              filtered_cloud_2.push_back(cloud_2[i]);
            }
        }

      //The seed was unfruitful: we need 4 points to compute a rigid motion
      // NB, xfc Feb 2023: the following test was  not stringent enough
      // if(filtered_cloud_2.empty())   return false;
      if(filtered_cloud_2.size() < 4)    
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
        this->m_point_cloud_2[i] = registered_points[i];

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
      std::vector<Point_3> registered_points;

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
        this->m_point_cloud_2[i] = registered_points[i];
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
    unsigned
    T_Iterative_aligner<StructureType, Seeder, ScoreComputer>::
    detect_fixed_point(const Alignment_type& alignment)
    {
      //We detect any cycle in the alignments, to do so we use the alignment string
      std::string alignment_string = this->compute_alignment_string(alignment);

      //std::cerr << "<<" <<  alignment_string << ">>\n"; // xfc
      
      //search for an identical alignment string in the previous alignments
      typename std::vector<std::string>::iterator it = std::find(this->m_alignment_strings.begin(), this->m_alignment_strings.end(), alignment_string);

      //record the cycle length
      unsigned cycle_length = std::distance(it, this->m_alignment_strings.end());

      // string not found: distance is 0, so that the alignment is pushed
      if(!cycle_length)
        this->m_alignment_strings.push_back(alignment_string);
      
      // if string is found: then the length of the cycle is actually cycle_length-1
      return cycle_length;
    };


    template <class StructureType, class Seeder, class ScoreComputer>
    std::string
    T_Iterative_aligner<StructureType, Seeder, ScoreComputer>::
    compute_alignment_string(const Alignment_type& alignment)const
    {
      std::stringstream ss;
      for(typename Alignment_type::const_iterator it = alignment.begin();  it != alignment.end();   it++)
        ss << it->first << it->second;
	//ss << boost::str(boost::format("-%s-%s--") % it->first % it->second);//xfc: to plot alignments
      
      return ss.str();
    };

    template <class StructureType, class Seeder, class ScoreComputer>
    void
    T_Iterative_aligner<StructureType, Seeder, ScoreComputer>::
    work(const Structure_type& struct_1, const Structure_type& struct_2, const Seed_type& seed, unsigned verbose, std::ostream& log)
    {
      //First compute initial 3D superposition 
      // The initial superposition can be weighted (see Dave Ritchie Kpax paper for details)
      if(!this->perform_initial_3D_superposition(seed))
        return;

      //As a fail safe, we break after a fixed number of iterations, user defined (10000 by default)
      for(unsigned i = 0; i < this->s_num_iterations; i++)
        {
	  if((verbose == 1 || verbose == 3) &&(i==0)) log << "(i, lRMSD, size) ";
	  
          //compute a new energy matrix
          this->perform_DP_step(struct_1, struct_2);
          //search for the best alignment (path in the energy matrix)
          unsigned opt = this->find_optimal_index();
	  
          //if the current alignment is best, record it
          if(this->m_D[opt].first > this->m_optimal_alignment.first)
            this->m_optimal_alignment = this->m_D[opt];

          //detect cycles
          unsigned cycle_length = this->detect_fixed_point(this->m_D[opt].second);

	  // recall that if cycle_length > 0: there is a cycle of length cycle_length-1
          if(cycle_length)
            {
              //output info
              if(verbose == 1 || verbose == 3){
		log << boost::str(boost::format("\nConverged to a %s-cycle after %s iterations\n") % (cycle_length-1) % (i+1));
		// dump info on the monotonicity of lRMSD
		bool decreasing;
		unsigned staircase;
		check_lRMSDS_monotony(decreasing, staircase);
		if (decreasing) log << "Decreasing lRMSDs true\n";
		else log << boost::str(boost::format("Decreasing lRMSDs false: increasing at iteration index %s\n") % staircase);
	      }

              //record number of iterations to convergence: num iter = i+1
              this->m_seed_iterations.push_back(i+1);
              //clear the recorded alignments for this seed
              this->m_alignment_strings.clear();
	      // clear the recorded lrmsds for this seed
	      m_lRMSDs.clear();
	      
              break;//exit for loop
            }//cycle_length

          //no fixed point detected, continue the loop -> perform a new transformation

          this->perform_3D_superposition(this->m_D[opt].second);
          double lRMSD = this->compute_current_RMSD(this->m_D[opt].second);
	  m_lRMSDs.push_back(lRMSD);
          this->m_score_points.push_back(Point_2(lRMSD, this->m_D[opt].first));
	  
	  //if(verbose == 1 || verbose == 3) log << "Current iteration " << i << " " << lRMSD << "\n";
	  if(verbose == 1 || verbose == 3) log <<  boost::str(boost::format("(%s, %.5f, %d) ") % i % lRMSD % this->m_D[opt].second.size());
        }// for s_num_iterations
    };

    template <class StructureType, class Seeder, class ScoreComputer>
    void     T_Iterative_aligner<StructureType, Seeder, ScoreComputer>::
    check_lRMSDS_monotony(bool& decreasing, unsigned& staircase) const{
      decreasing = true;
      int i, n = m_lRMSDs.size();
      for(i=1; i<n; i++){
	double d = m_lRMSDs[i]-m_lRMSDs[i-1];
	if (d>0){
	  decreasing = false;
	  staircase=i-1;
	}
      }
    }

    template <class StructureType, class Seeder, class ScoreComputer>
    double     T_Iterative_aligner<StructureType, Seeder, ScoreComputer>::
    compute_current_RMSD(const Alignment_type& alignment)
    {
      double RMSD = 0;

      //Get the points for the registration
      for(typename Alignment_type::const_iterator it = alignment.begin();
          it != alignment.end();
          it++)
        RMSD += CGAL::squared_distance(this->m_point_cloud_1[it->first], this->m_point_cloud_2[it->second]);

      return CGAL::sqrt(RMSD/alignment.size());
    }

    template <class StructureType, class Seeder, class ScoreComputer>
    void
    T_Iterative_aligner<StructureType, Seeder, ScoreComputer>::
    write_statistics(std::ostream& out_stats, std::ostream& out_scores) const
    {
      out_stats << this->m_seed_iterations.size() << " seeds" << std::endl;
      out_stats << "Number of iterations per seed: " << std::endl;
      unsigned no_convergence = 0;
      for(typename std::vector<unsigned>::const_iterator it = this->m_seed_iterations.begin(); it != this->m_seed_iterations.end(); it++)
        if(*it >= Self::s_num_iterations)
          no_convergence++;
        else
          out_stats << *it << std::endl;
      out_stats << no_convergence << " seeds did not converge" << std::endl;
      
      //To perform pareto calculations
      for(typename std::vector<Point_2>::const_iterator it = this->m_score_points.begin(); it != this->m_score_points.end(); it++)
        out_scores << it->x() << " " << it->y() << std::endl;
    };

  }//end namespace CSB
}//end namespace SBL


#endif
