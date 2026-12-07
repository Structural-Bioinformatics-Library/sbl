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
#ifndef _SBL_CSB_ITERATIVE_IDENTITY_ALIGNER_HPP_
#define _SBL_CSB_ITERATIVE_IDENTITY_ALIGNER_HPP_

/** \file Iterative_aligner_identity.hpp
    \brief Given two conformation of an identical structure,
    use an iterative strategy to find the common parts.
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

#include <boost/algorithm/string.hpp>
#include <boost/format.hpp>

#include <SBL/GT/Point_cloud_rigid_registration_3.hpp>

namespace SBL
{
  namespace CSB
  {

    template <class StructureType, class Seeder, class ScoreComputer>
    class T_Iterative_aligner_identity;

    /**
       \sbl_add_package_main_class{Iterative_alignment, T_Iterative_aligner_identity,

       \details Given two structures, align them using the iterative strategy.
       }
    */

    template <class StructureType, class Seeder, class ScoreComputer>
    class T_Iterative_aligner_identity
    {

    public:

      typedef ScoreComputer                                                             Score_computer;

      typedef StructureType                                                             Structure_type;

      typedef T_Iterative_aligner_identity<Structure_type, Seeder, Score_computer>      Self;

      typedef typename CGAL::Cartesian<double>::Point_3                                 Point_3;

      typedef std::pair<int, int>                                                       Aligned_pair;

      typedef std::vector<Aligned_pair>                                                 Alignment_type;

      typedef std::vector<Point_3>                                                      Point_cloud;

      typedef SBL::GT::T_Point_cloud_rigid_registration_3<>                             Point_cloud_rigid_registration_3;

      typedef double                                                                    Score_type;

      typedef typename Seeder::Seed_type                                                Seed_type;

    private:

      //! The best local alignment
      Alignment_type m_alignment;

      //! First structure as point cloud (for rigid transformations)
      Point_cloud m_point_cloud_1;

      //! Second structure as point cloud (for rigid transformations)
      Point_cloud m_point_cloud_2;

      //! The seeder
      Seeder m_seeder;

      //! Alignment score
      Score_type m_alignment_score;

      //! The score outputed by the seeder
      Score_type m_seeder_score;

      //! The number of iterations before reaching a fixed point per seed
      std::vector<unsigned> m_seed_iterations;

      //! The alignment strings so far
      std::vector<std::string> m_alignment_strings; 

      //! The distance threshold for considering an alignment pair
      static double s_distance_threshold;

      //! The successive lrmsd obtained during a run with one seed
      std::vector<double> m_lRMSDs;

      //! The number of repeats
      static unsigned s_num_iterations;

    public:

      inline T_Iterative_aligner_identity() : m_alignment_score(0) {};

    public:

      template <class OutputIterator>
      Score_type operator()(const Structure_type& struct_1, const Structure_type& struct_2, OutputIterator out, unsigned verbose = 0, std::ostream& log = std::cout);

      static inline void add_options(boost::program_options::options_description& options);

      // inline void set_seeder(Seeder seeder) {this->m_seeder = &seeder; }; 

      inline Seeder& get_seeder() {return this->m_seeder; }; 

      inline double get_seeder_score(void)const {return this->m_seeder_score; };

      inline void write_statistics(std::ostream& out_stats, std::ostream& out_scores) const;

    private:

      inline void work(const Structure_type& structure_one, const Structure_type& structure_two, const Seed_type& seed, unsigned verbose, std::ostream& out);

      inline double perform_alignment_step(const Structure_type& struct_1, const Structure_type& struct_2, Alignment_type& alignment);

      inline void perform_initial_3D_superposition(const Seed_type& seed);

      inline void perform_3D_superposition(const Alignment_type& alignment);
      
      inline void check_lRMSDS_monotony(bool& decreasing, unsigned& staircase) const;
      
      inline double compute_current_RMSD(const Alignment_type& alignment);

      //Init structures necessary for later computations (SSE map and point cloud)
      inline void initialize_in_built_structures_1(const Structure_type& structure);

      inline void initialize_in_built_structures_2(const Structure_type& structure);

      // return 0 is alignment is new, or cycle_length+1 if a cycle has been found
      inline unsigned detect_fixed_point(const Alignment_type& alignment);

      inline std::string compute_alignment_string(const Alignment_type& alignment)const;

    };//end class T_Iterative_aligner_identity

    template <class StructureType, class Seeder, class ScoreComputer>
    unsigned
    T_Iterative_aligner_identity<StructureType, Seeder, ScoreComputer>::s_num_iterations = 10000;

    template <class StructureType, class Seeder, class ScoreComputer>
    double
    T_Iterative_aligner_identity<StructureType, Seeder, ScoreComputer>::s_distance_threshold = 2.0;

    template <class StructureType, class Seeder, class ScoreComputer>
    template <class OutputIterator>
    typename T_Iterative_aligner_identity<StructureType, Seeder, ScoreComputer>::Score_type
    T_Iterative_aligner_identity<StructureType, Seeder, ScoreComputer>::
    operator()(const Structure_type& struct_1, const Structure_type& struct_2, OutputIterator out, unsigned verbose, std::ostream& log)
    {
      //INIT
      this->initialize_in_built_structures_1(struct_1);
      this->initialize_in_built_structures_2(struct_2);

      //COMPUTE THE SEEDS AND SEEDER SCORE
      // if(this->m_seeder == NULL)
      //   this->m_seeder = new Seeder();

      this->m_seeder_score = (this->m_seeder)(struct_1, struct_2);

      if(verbose == 1 || verbose == 3)
        log << "\n+++Seeder score: " << this->m_seeder_score << std::endl
            << "+++Performing iterative alignment with " << this->m_seeder.get_num_seeds() << " seeds..." << std::endl;

      // Iteration on all seeds
      for(typename Seeder::Seed_iterator it = this->m_seeder.seeds_begin();  it != this->m_seeder.seeds_end();  it++){
	if(verbose>0)
	  log << boost::str(boost::format("(id case)Iter %d out of %d with seed of size %d\n") % 
			    (1+std::distance(m_seeder.seeds_begin(),it)) % m_seeder.get_num_seeds() % (*it).size());
        this->work(struct_1, struct_2, *it, verbose, log);
      }
      //put in output iterator
      for(typename Alignment_type::iterator it = this->m_alignment.begin();          it != this->m_alignment.end();          it++)
        *out = std::make_pair(it->first, it->second);
      
      //return the score
      return this->m_alignment_score;
    };

    template <class StructureType, class Seeder, class ScoreComputer>
    void
    T_Iterative_aligner_identity<StructureType, Seeder, ScoreComputer>::
    add_options(boost::program_options::options_description& options)
    {
      //Seeder::add_options(options);
      //Score_computer::add_options(options);
      options.add_options()
        ("pair-dist-threshold", boost::program_options::value<double>(&s_distance_threshold)->default_value(2), "Distance threshold for adding a pair in the alignment")
        ("num-iter", boost::program_options::value<unsigned>(&s_num_iterations)->default_value(10000), "Number of bootstrap iterations");
    };


    template <class StructureType, class Seeder, class ScoreComputer>
    void
    T_Iterative_aligner_identity<StructureType, Seeder, ScoreComputer>::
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
    T_Iterative_aligner_identity<StructureType, Seeder, ScoreComputer>::
    initialize_in_built_structures_2(const Structure_type& structure)
    {
      for(typename Structure_type::const_iterator it = structure.begin();
          it != structure.end();
          it++)
        //init the point cloud
        this->m_point_cloud_2.push_back(Point_3(it->x(), it->y(), it->z()));
    };

    template <class StructureType, class Seeder, class ScoreComputer>
    void
    T_Iterative_aligner_identity<StructureType, Seeder, ScoreComputer>::
    perform_initial_3D_superposition(const Seed_type& seed)
    {
      Point_cloud_rigid_registration_3 registration;
      //std::vector<double> weights;
      Point_cloud cloud_1, cloud_2;
      std::vector<Point_3> registered_points;

      //Get the weights and points for the first registration
      // The seed type contains a pair: 1. Score, 2. Alignment_pair
      for(typename Seed_type::const_iterator it = seed.begin();
          it != seed.end();
          it++)
        {
          cloud_1.push_back(this->m_point_cloud_1[(it->second).first]);
          cloud_2.push_back(this->m_point_cloud_2[(it->second).second]);
        }

      //perform the first round of structural fitting (with K score as weights)
      //registration.set_weights(weights);
      registration(cloud_1, cloud_2, std::back_inserter(registered_points));

      //transform the second point cloud w.r.t that transformation
      registered_points.clear();
      
      Point_3 centroid_2 = CGAL::centroid(cloud_2.begin(), cloud_2.end());
      //Point_3 centroid_1 = CGAL::centroid(this->m_point_cloud_1.begin(), this->m_point_cloud_1.end());
      registration.transform(this->m_point_cloud_2, centroid_2, std::back_inserter(registered_points));

      //update the main point cloud
      for(std::size_t i = 0; i < this->m_point_cloud_2.size(); i++)
        this->m_point_cloud_2[i] = registered_points[i];

    };


    template <class StructureType, class Seeder, class ScoreComputer>
    double
    T_Iterative_aligner_identity<StructureType, Seeder, ScoreComputer>::
    perform_alignment_step(const Structure_type& struct_1, const Structure_type& struct_2, Alignment_type& alignment)
    {
      Score_computer scorer;
      double score = 0;

      // We create this map to access the residues of the second structure from their resid
      std::map<unsigned, unsigned> resid_to_index_map;
      for(unsigned j = 0; j < struct_2.size(); j++)
        resid_to_index_map[struct_2[j].residue_sequence_number()] = j;

      for(unsigned i = 0; i < struct_1.size(); i++)
        {
          if(resid_to_index_map.find(struct_1[i].residue_sequence_number()) == resid_to_index_map.end()) continue;

          unsigned j = resid_to_index_map.at(struct_1[i].residue_sequence_number());
          double distance = CGAL::sqrt(CGAL::squared_distance(this->m_point_cloud_1[i], this->m_point_cloud_2[j]));
          if(distance < this->s_distance_threshold)
            {
              alignment.push_back(std::make_pair(i, j));
              score += scorer(this->m_point_cloud_1[i], this->m_point_cloud_2[j]);
            }

        }
      return score;
    };

    template <class StructureType, class Seeder, class ScoreComputer>
    void
    T_Iterative_aligner_identity<StructureType, Seeder, ScoreComputer>::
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
    std::string
    T_Iterative_aligner_identity<StructureType, Seeder, ScoreComputer>::
    compute_alignment_string(const Alignment_type& alignment)const
    {
      std::stringstream ss;
      //Since this is identity, the first part of the alignment is enough to characterize it
      for(typename Alignment_type::const_iterator it = alignment.begin();          it != alignment.end();          it++)
        ss << it->first;
      return ss.str();
    };

    template <class StructureType, class Seeder, class ScoreComputer>
    unsigned
    T_Iterative_aligner_identity<StructureType, Seeder, ScoreComputer>::
    detect_fixed_point(const Alignment_type& alignment)
    {
      //We detect any cycle in the alignments, to do so we use the alignment string
      std::string alignment_string = this->compute_alignment_string(alignment);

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
    void
    T_Iterative_aligner_identity<StructureType, Seeder, ScoreComputer>::
    work(const Structure_type& struct_1, const Structure_type& struct_2, const Seed_type& seed, unsigned verbose, std::ostream& log)
    {

      //Then compute initial 3D superposition (see paper for details)
      this->perform_initial_3D_superposition(seed);

      //As a fail safe, we break after a fixed number of iterations, user defined (10000 by default)
      for(unsigned i = 0; i < this->s_num_iterations; i++)
        {
	  if((verbose == 1 || verbose == 3) &&(i==0)) log << "(i, lRMSD, size) ";
	  
          Alignment_type alignment;

          //get the alignment
          double score = this->perform_alignment_step(struct_1, struct_2, alignment);

          if(alignment.empty())
            {
              this->m_alignment_strings.clear();
              break;
            }

          //record the alignment if it is the current best
          if(score > this->m_alignment_score)
            {
              this->m_alignment_score = score;
              this->m_alignment = alignment;
            }

          unsigned cycle_length = this->detect_fixed_point(alignment);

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
              //record number of iterations to convergence
              this->m_seed_iterations.push_back(i+1);
              //clear the recorded alignments
              this->m_alignment_strings.clear();
	      // clear the recorded lrmsds
	      m_lRMSDs.clear();
	      
              break;//exit for loop
            }

          this->perform_3D_superposition(alignment);
	  double lRMSD = this->compute_current_RMSD(alignment);
	  m_lRMSDs.push_back(lRMSD);
	   
	  //if(verbose == 1 || verbose == 3) log << "Current iteration " << i << " " << lRMSD << "\n";
	  if(verbose == 1 || verbose == 3) log <<  boost::str(boost::format("(%s, %.5f, %d) ") % i % lRMSD % alignment.size());
        }
    };

   template <class StructureType, class Seeder, class ScoreComputer>
    void     T_Iterative_aligner_identity<StructureType, Seeder, ScoreComputer>::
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
    double     T_Iterative_aligner_identity<StructureType, Seeder, ScoreComputer>::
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
    void     T_Iterative_aligner_identity<StructureType, Seeder, ScoreComputer>::
    write_statistics(std::ostream& out_stats, std::ostream& out_scores) const
    {
      // Yet to implement
      return;
    }
  }//end namespace CSB
}//end namespace SBL


#endif
