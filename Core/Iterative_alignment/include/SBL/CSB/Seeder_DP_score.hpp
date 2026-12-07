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
#ifndef _SBL_CSB_SEEDER_DP_SCORE_HPP_
#define _SBL_CSB_SEEDER_DP_SCORE_HPP_

#include <queue>
#include <random>
#include <boost/format.hpp>

/** \file Seeder_DP_score.hpp
    \brief Given two structures (as list of cannonized C-alpha paths), compute the scores and find suitable seeds for the iterative aligner.  
   \author F. Cazals and T. Dreyfus and R. Tetley
   \details 
   <b>Namespace</b>: None\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :  None

*/


// xfc definition of sequences
#include <SBL/CSB/Alignment_engine_sequences_seqan.hpp>
#include <SBL/CSB/Alignment_sequence.hpp>

namespace SBL
{
  namespace CSB
  {

    template <class StructureType, class ScoreComputer>
    class T_Seeder_DP_score;


    /**
       \sbl_add_package_main_class{Iterative_alignment, T_Seeder_DP_score,
       Given two structures\, align them using Seeder_DP_score,
       \details Given two structures\, align them using Seeder_DP_score.
       }
    */

    template <class StructureType, class ScoreComputer>
    class T_Seeder_DP_score
    {

    public:
      // StructureType: T_Structure_for_kpax, see Structure_for_kpax.hpp
      typedef StructureType                                 Structure_type;

      // xfc: types recovered to form the sequence of that structure
      typedef typename Structure_type::Residue Residue;
      typedef typename Structure_type::Alignment_residue Alignment_residue;

      // xfc let us try to perform an alignment of sequences using the Alignment_residue
      typedef SBL::CSB::T_Alignment_sequence<Alignment_residue>  Alignment_sequence;
      typedef SBL::CSB::T_Alignment_engine_sequences_seqan<Structure_type>  Alignment_sequence_engine;
      typedef typename Alignment_sequence_engine::Alignment_type Alignment_type;

      
      // Machinery for seeds and stuff via DP
      typedef ScoreComputer                                 Score_computer;

      typedef T_Seeder_DP_score<Structure_type,  Score_computer>             Self;

      typedef typename Structure_type::value_type           Canonized_residue;

      typedef typename Canonized_residue::Canonized_segment Canonized_segment;

      typedef typename Canonized_residue::SSE_Type          SSE_Type;

      typedef typename Score_computer::K                    K;

      typedef typename Score_computer::Score_type           Score_type;

      typedef typename K::Point_3                           Point_3;

      typedef typename K::Point_2                           Point_2;

      typedef std::pair<int, int>                           Aligned_pair;

      typedef std::pair<Score_type, Aligned_pair>           Seed_pair;

      typedef std::vector<Seed_pair>                        Seed_type;

      typedef typename std::vector<Seed_type>::iterator     Seed_iterator;

      //An enum to know in which direction to back track
      // U: Up, L: Left, UL: Upper-left, S:Source
      enum DP_direction {U, L, UL, S};

      //Designed this way in prevision of (1-epsilon)OPT version
      struct DP_matrix_item
      {
        Score_type score;
        DP_direction opt_direction;

        DP_matrix_item()
          : score(0),
            opt_direction(DP_direction::S)
        {};
      };

      // typedef std::pair<Score_type, DP_direction>           DP_matrix_item;

      typedef std::vector<DP_matrix_item>                   DP_matrix;

      typedef std::vector<Score_type>                       Score_matrix;

    private:
      //! \name Attributes
      //! @{

      //! The matrix containing the K scores
      std::vector<double> m_scores;

      //! The matrix containing all the solutions of the dynamic programming
      DP_matrix m_D;

     
      //! The seeds
      std::vector<Seed_type> m_seeds;

      //! Optimal score
      Score_type m_opt;

      
      //! Min admissible size for a seed
      static unsigned s_min_seed_size;

      //! Num random seeds
      static unsigned s_num_random_seeds;

      //! Gap penalty parameter
      static double s_rho;

      //! Threshold for K score seeds
      static double s_score_thr;

      //! Filename for k score matrix
      static std::string s_score_filename;

      //! Filename for seed alignment
      static std::string s_align_filename;

      // introduce a bias when there is sequence identity
      static double s_id_bias;

      //! @}
      //! \name Constructors
      //! @{

    public:

      //! Default constructor
      inline T_Seeder_DP_score();

      //! Copy constructor
      inline T_Seeder_DP_score(const Self& other);

      //! @}
      //! \name Internal public methods
      //! @{

    public:

      inline Score_type operator()(const Structure_type& struct_1, const Structure_type& struct_2);

      static inline void add_options(boost::program_options::options_description& options);

      inline Seed_iterator seeds_begin() {return this->m_seeds.begin(); };

      inline Seed_iterator seeds_end() {return this->m_seeds.end(); };

      inline std::size_t get_num_seeds() {return this->m_seeds.size(); };

      //! @}
      //! \name Internal private methods
      //! @{

    private:

      inline void work(const Structure_type& structure_one, const Structure_type& structure_two, bool matrix_loaded);

      inline void get_optimal_alignment(const Structure_type& struct_1, const Structure_type& struct_2, Seed_type& alignment);

      //Get gap penalty for the first chain
      inline double get_gap_penalty(unsigned i, const Structure_type& s);

      inline double get_multiplicity(const Canonized_residue& CA_i, const Canonized_residue& CA_j);

      inline void load_score_matrix(const Structure_type& struct_1, const Structure_type& struct_2);

      inline void write_score_matrix(const Structure_type& struct_1, const Structure_type& struct_2);
      
      inline void dump_buffer(Seed_type& buffer);
      
      //xfc
      //inline void get_sequence(const Structure_type& structure, Alignment_sequence*& pseq);
      inline double get_seed_from_sequence_alignment(const Structure_type& struct_1, const Structure_type& struct_2);
      inline double get_random_seeds(const Structure_type& struct_1, const Structure_type& struct_2);

      inline double find_seeds(const Structure_type& struct_1, const Structure_type& struct_2, const Seed_type& score_and_alignment);
      inline void load_seed_alignment(const Structure_type& struct_1, const Structure_type& struct_2, Seed_type& score_and_alignment);

      inline void write_distance_histograms(const Structure_type& struct_1, const Structure_type& struct_2);

      //! @}

    }; //end class T_Seeder_DP_score

    // min seed size to launch the iterative calculation
    template <class StructureType, class ScoreComputer>
    unsigned T_Seeder_DP_score<StructureType, ScoreComputer>::s_min_seed_size = 4;
    
    // num random seeds if seeds found by the algo are too small
    template <class StructureType, class ScoreComputer>
    unsigned T_Seeder_DP_score<StructureType, ScoreComputer>::s_num_random_seeds = 5;

    //approximate rho, could get more precise version
    template <class StructureType, class ScoreComputer>
    double T_Seeder_DP_score<StructureType, ScoreComputer>::s_rho = 0.1;

    template <class StructureType, class ScoreComputer>
    double T_Seeder_DP_score<StructureType, ScoreComputer>::s_score_thr = 0.05;

    //k score matrix filename
    template <class StructureType, class ScoreComputer>
    std::string T_Seeder_DP_score<StructureType, ScoreComputer>::s_score_filename = "";

    //k score matrix filename
    template <class StructureType, class ScoreComputer>
    std::string T_Seeder_DP_score<StructureType, ScoreComputer>::s_align_filename = "";

    template <class StructureType, class ScoreComputer>
    double T_Seeder_DP_score<StructureType, ScoreComputer>::s_id_bias = 1.0;

    //Implementation
    template <class StructureType, class ScoreComputer>
    T_Seeder_DP_score<StructureType, ScoreComputer>::
    T_Seeder_DP_score()
    {
    };

    //Implementation
    template <class StructureType, class ScoreComputer>
    T_Seeder_DP_score<StructureType, ScoreComputer>::
    T_Seeder_DP_score(const Self& other)
    {
    };

    template <class StructureType, class ScoreComputer>
    void
    T_Seeder_DP_score<StructureType, ScoreComputer>::
    add_options(boost::program_options::options_description& options)
    {
      Score_computer::add_options(options);
      options.add_options()
        ("seeder-gap-penalty", boost::program_options::value<double>(&s_rho)->default_value(0.1), "Gap penalty")
        ("seeder-thr", boost::program_options::value<double>(&s_score_thr)->default_value(0.05), "K score threshold to select seeds")
        ("seeder-id-bias", boost::program_options::value<double>(&s_id_bias)->default_value(1.0), "K score multiplicity bias when there is sequence identity")
        ("seeder-score-matrix", boost::program_options::value<std::string>(&s_score_filename)->default_value(""), "K score matrix file")
        ("seeder-seed-alignment", boost::program_options::value<std::string>(&s_align_filename)->default_value(""), "Alignment file");
    }

    template <class StructureType, class ScoreComputer>
    void
    T_Seeder_DP_score<StructureType, ScoreComputer>::
    load_seed_alignment(const Structure_type& struct_1, const Structure_type& struct_2, Seed_type& score_and_alignment)
    {
      assert(!this->m_scores.empty());

      std::map<unsigned, unsigned> res_id_to_index_map_one;
      std::map<unsigned, unsigned> res_id_to_index_map_two;

      for(std::size_t i = 0; i < struct_1.size(); i++)
        res_id_to_index_map_one[struct_1[i].residue_sequence_number()] = i;

      for(std::size_t i = 0; i < struct_2.size(); i++)
        res_id_to_index_map_two[struct_2[i].residue_sequence_number()] = i;

      //read the file
      std::ifstream alignment_file(this->s_align_filename.c_str());
      std::string line;
      while(std::getline(alignment_file, line))
        {
          std::stringstream ss(line);
          unsigned i, j;
          ss >> i;
          ss >> j;
          Aligned_pair ij = std::make_pair(res_id_to_index_map_one.at(i), res_id_to_index_map_two.at(j));
          score_and_alignment.push_back(std::make_pair(this->m_scores[struct_2.size() * i + j], ij));
        }
    }


    template <class StructureType, class ScoreComputer>
    void
    T_Seeder_DP_score<StructureType, ScoreComputer>::
    load_score_matrix(const Structure_type& struct_1, const Structure_type& struct_2)
    {
      //initialize the k score matrix
      this->m_scores.assign(struct_1.size() * struct_2.size(), 0);

      //read the file
      std::ifstream matrix(this->s_score_filename.c_str());
      std::string line;
      while(std::getline(matrix, line))
        {
          std::stringstream ss(line);
          unsigned i, j;
          double score;
          ss >> i;
          ss >> j;
          ss >> score;
          //the matrix files are indexed from 1 to n in Dave's output files...
          i--;
          j--;
          this->m_scores[struct_2.size() * i + j] = score;
        }
    }

    template <class StructureType, class ScoreComputer>
    double
    T_Seeder_DP_score<StructureType, ScoreComputer>::
    get_gap_penalty(unsigned i, const Structure_type& s)
    {

      //if it is the begining of the chain
      if(i == 0) return this->s_rho;

      //condition to check wether a chain break (see dave ritichie's paper)
      if(CGAL::sqrt(CGAL::squared_distance(s[i].get_coordinates(), s[i-1].get_coordinates())) > (1.5 * 3.8))
        return 0;

      SSE_Type sse_i = s[i].get_SSE_type();
      SSE_Type sse_i_minus_1 = s[i-1].get_SSE_type();
      
      //gap penalty policy explained in dave ritchie's paper
      if(sse_i == sse_i_minus_1)
        if(sse_i == SSE_Type::HELIX_TYPE)
          return 2 * this->s_rho;
        else if(sse_i == SSE_Type::SHEET_TYPE)
          return this->s_rho;
        else
          return this->s_rho / 2;
      else
        return this->s_rho;
    };

    template <class StructureType, class ScoreComputer>
    void
    T_Seeder_DP_score<StructureType, ScoreComputer>::
    write_score_matrix(const Structure_type& struct_1, const Structure_type& struct_2)
    {
      assert(!this->m_scores.empty());
      std::ofstream out("score.csv");
      for(unsigned i = 0; i < struct_1.size(); i++)
        out << "," << i;
      out << std::endl;
      for(unsigned j = 0; j < struct_2.size(); j++)
        {
          std::stringstream ss;
          ss << j;
          for(unsigned i = 0; i < struct_1.size(); i++)
            {
              double K_ij = this->m_scores[struct_2.size() * i + j];
              ss << "," << std::setprecision(6) << std::fixed << K_ij;
            }
          out << ss.str() << std::endl;
        }
      out.close();
    }

    template <class StructureType, class ScoreComputer>
    void
    T_Seeder_DP_score<StructureType, ScoreComputer>::
    work(const Structure_type& struct_1, const Structure_type& struct_2, bool matrix_loaded)
    {
      //Index 0 represents the case where no residue is taken from the corresponding chain
      //So in the following we substract one to each index to access residues in the structures
      this->m_D.assign((struct_1.size() + 1) * (struct_2.size() + 1), DP_matrix_item());
      if(!matrix_loaded)
        this->m_scores.assign(struct_1.size() * struct_2.size(), 0);


      //exclusively for Kpax, must find a better way
      bool spatial = !( struct_1.size() > 180 && struct_2.size() > 180);

      // Intially: the K-score designed by Dave; made generic here
      Score_computer score_computer(spatial);

      for(unsigned i = 1; i < struct_1.size() + 1; i++)
        {
          for(unsigned j = 1; j < struct_2.size() + 1; j++)
            {
              //gap extension for residue i of chain A
              double P_A_i = this->get_gap_penalty(i-1, struct_1);;
              //gap extension for residue j of chain B
              double P_B_j = this->get_gap_penalty(j-1, struct_2);
              //K score
              double score_ij = this->m_scores[struct_2.size() * (i - 1) + j - 1];
              if(!matrix_loaded)
                {
                  //If the matrix is not loaded, compute and update the scores
                  score_ij = score_computer(struct_1[i-1], struct_2[j-1]);
                  this->m_scores[struct_2.size() * (i - 1) + j - 1] = score_ij;
                }

              //If we are comparing identical residues, we boost the contribution of the K score
              double multiplicity = 1;
              if(struct_1[i-1].residue_name().compare(struct_2[j-1].residue_name()) == 0)
                multiplicity = this->s_id_bias;
              //In the scenario where i and j are matched, the score will be D[i-1, j-1] + Kij
              // Note that we linearize the matrix so that D[i, j] = D[i * (chain B size) + j]
              double ij_match = this->m_D[(struct_2.size() + 1) * (i - 1) + j - 1].score + multiplicity * score_ij;
              //We add a gap instead of the i-th residue of chain A. The score is then: D[i, j-1] - PAi
              double i_gap = this->m_D[(struct_2.size() + 1) * i + j - 1].score - P_A_i;
              //We add a gap instead of the j-th residue of chain B. The score is then: D[i-1, j] - PBj
              double j_gap = this->m_D[(struct_2.size() + 1) * (i - 1) + j].score - P_B_j;

              //score scenario, adding the pair ij is the best solution
              if((ij_match >= i_gap) and (ij_match >= j_gap))
                {
                  //update the score
                  this->m_D[(struct_2.size() + 1) * i + j].score = ij_match;
                  //update the backtrace
                  this->m_D[(struct_2.size() + 1) * i + j].opt_direction = DP_direction::UL;
                }
              //second scenario, adding a gap on chain A is the best solution
              else if ((i_gap >= ij_match) and (i_gap >= j_gap))
                {
                  //update the score
                  this->m_D[(struct_2.size() + 1) * i + j].score = i_gap;
                  //update the backtrace 
                  this->m_D[(struct_2.size() + 1) * i + j].opt_direction = DP_direction::L;
                }
              //third scenario, adding a gap on chain B is the best solution
              else
                {
                  //update the score
                  this->m_D[(struct_2.size() + 1) * i + j].score = j_gap;
                  //update the backtrace
                  this->m_D[(struct_2.size() + 1) * i + j].opt_direction = DP_direction::U;
                }
            }
        }
    }

    template <class StructureType, class ScoreComputer>
    void
    T_Seeder_DP_score<StructureType, ScoreComputer>::
    get_optimal_alignment(const Structure_type& struct_1, const Structure_type& struct_2, Seed_type& score_and_alignment)
    {

      std::size_t opt = 0;
      for(std::size_t index = 0; index < this->m_D.size(); index++)
        if(this->m_D[index].score > this->m_D[opt].score)
          opt = index;

      //record optimal score
      this->m_opt = this->m_D[opt].score;

      std::size_t i = opt / (struct_2.size() + 1);
      std::size_t j = opt % (struct_2.size() + 1);

      while(this->m_D[(struct_2.size() + 1) * i + j].opt_direction != DP_direction::S)
        {
          //add the pair ij to the alignment
          if(this->m_D[(struct_2.size() + 1) * i + j].opt_direction == DP_direction::UL)
            {
              //Done in this order because of the way the DP matrix is constructed,
              // index 0 corresponds to the case where we don't take any residue
              // so all the correct indices at a stage are i-1 and j-1
              i--;
              j--;
              double score_ij = this->m_scores[struct_2.size() * i + j];
              Aligned_pair ij = std::make_pair(i, j);
              score_and_alignment.push_back(std::make_pair(score_ij, ij));
            }
          //add a gap in chain A
          else if(this->m_D[(struct_2.size() + 1) * i + j].opt_direction == DP_direction::L)
            {
              j--;
              Aligned_pair gap_j = std::make_pair(-1, j);
              score_and_alignment.push_back(std::make_pair(-1, gap_j));
            }
          //add a gap in chain B
          else if(this->m_D[(struct_2.size() + 1) * i + j].opt_direction == DP_direction::U)
            {
              i--;
              Aligned_pair i_gap = std::make_pair(i, -1);
              score_and_alignment.push_back(std::make_pair(-1, i_gap));
            }
        }
    };

    template <class StructureType, class ScoreComputer>
    void
    T_Seeder_DP_score<StructureType, ScoreComputer>::
    write_distance_histograms(const Structure_type& struct_1, const Structure_type& struct_2)
    {
      std::ofstream minus3("dist_m_3.txt");
      std::ofstream minus2("dist_m_2.txt");
      std::ofstream minus1("dist_m_1.txt");
      std::ofstream plus1("dist_p_1.txt");
      std::ofstream plus2("dist_p_2.txt");
      std::ofstream plus3("dist_p_3.txt");
      for(std::size_t i = 0; i < struct_1.size(); i++)
        for(std::size_t j = 0; j < struct_2.size(); j++)
          {
            const Canonized_residue& CA_i = struct_1[i];
            const Canonized_residue& CA_j = struct_2[j];
            if (CA_i.is_in_segment(-3) & CA_j.is_in_segment(-3))
              minus3 << CGAL::sqrt(CGAL::squared_distance(CA_i[-3], CA_j[-3])) << std::endl;
            if (CA_i.is_in_segment(-2) & CA_j.is_in_segment(-2))
              minus2 << CGAL::sqrt(CGAL::squared_distance(CA_i[-2], CA_j[-2])) << std::endl;
            if (CA_i.is_in_segment(-1) & CA_j.is_in_segment(-1))
              minus1 << CGAL::sqrt(CGAL::squared_distance(CA_i[-1], CA_j[-1])) << std::endl;
            if (CA_i.is_in_segment(1) & CA_j.is_in_segment(1))
              plus1 << CGAL::sqrt(CGAL::squared_distance(CA_i[1], CA_j[1])) << std::endl;
            if (CA_i.is_in_segment(2) & CA_j.is_in_segment(2))
              plus2 << CGAL::sqrt(CGAL::squared_distance(CA_i[2], CA_j[2])) << std::endl;
            if (CA_i.is_in_segment(3) & CA_j.is_in_segment(3))
              plus3 << CGAL::sqrt(CGAL::squared_distance(CA_i[3], CA_j[3])) << std::endl;
          }

      minus3.close();
      minus2.close();
      minus1.close();
      plus1.close();
      plus2.close();
      plus3.close();
    };

    // Two types of seeds are sought: 
    // -- seed of sufficient score as Dave defined that
    // -- the overall alignment whithin which unmatched a.a. are removed -- gapless alignment
    // In both case, at least four points are required, for the rigid motion calculation to work
    template <class StructureType, class ScoreComputer>
    double
    T_Seeder_DP_score<StructureType, ScoreComputer>::
    find_seeds(const Structure_type& struct_1, const Structure_type& struct_2, const Seed_type& score_and_alignment)
    {
      Seed_type gapless_score_and_alignment;
      Seed_type buffer;
      double score = 0;
      std::cerr << "Seeder_DP_score:alignment size:" << score_and_alignment.size() << "\n";
      for(typename Seed_type::const_iterator it = score_and_alignment.begin();  it != score_and_alignment.end();    it++)
        {
          if(it->first >= this->s_score_thr)
            buffer.push_back(*it);
	  // store the seed if buffer is big enough; then clear buffer
          else {
              if(buffer.size() >= this->s_min_seed_size)
                this->m_seeds.push_back(buffer);
              buffer.clear();
            }

	  // assemble the overall alignemnt without gaps
          if(it->first >= 0){
              gapless_score_and_alignment.push_back(*it);
              score += it->first;
            }
        }
      // condition on size similar to that of buffer above
      if ( gapless_score_and_alignment.size()  >= this->s_min_seed_size)
	this->m_seeds.push_back(gapless_score_and_alignment);

      return score;
    };

    template <class StructureType, class ScoreComputer>
    void  T_Seeder_DP_score<StructureType, ScoreComputer>::dump_buffer(Seed_type& buffer){
      typename Seed_type::iterator itb = buffer.begin(), ite = buffer.end();
      std::cerr << "==Buffer:\n";
      for(; itb != ite; itb++){
	Seed_pair sp = *itb;
	std::cerr <<   boost::str(boost::format("index index score: %d %d %.3f\n") % 
				  sp.second.first %  sp.second.second %  sp.first);
      }
    }

/*    
    template <class StructureType, class ScoreComputer>
    void    T_Seeder_DP_score<StructureType, ScoreComputer>::
    get_sequence(const Structure_type& structure, Alignment_sequence*& pseq){
      typename Structure_type::Base::const_iterator itb = structure.begin(), ite = structure.end();
      std::vector<Residue> residues;
      for(; itb != ite; itb++) {
	 Residue* r = (Residue*)itb->residue();
	std::cout << r->residue_name() << "\n";
	residues.push_back(*r);
      }
      pseq = new Alignment_sequence(residues.begin(), residues.end());
    }
*/

    template <class StructureType, class ScoreComputer>
    double    T_Seeder_DP_score<StructureType, ScoreComputer>::
    get_seed_from_sequence_alignment(const Structure_type& struct_1, const Structure_type& struct_2){

      Alignment_sequence_engine engine(struct_1, struct_2);
      engine.set_blosum_80();
      engine.align();
      Alignment_type ali = engine.get_alignment();

      /* For the record:
      std::cout << "Alignment length from sequence : " << ali.size() << std::endl;
      std::cout << "Algorithm score : " << engine.get_score() << std::endl;
      std::cout << "Identity percentage : " << engine.get_identity_percentage() << std::endl;
      std::cout << "Similarity percentage : " << engine.get_similarity_percentage() << std::endl;
      std::cout << "dRMSD : " << engine.get_dRMSD() << std::endl;
      std::cout << "lRMSD : " << engine.get_lRMSD() << std::endl;
      */
      
      // Types are as follows

      // Alignment_engine.hpp
      //! Representation of two aligned units.
      // typedef std::pair<Alignment_unit_rep, Alignment_unit_rep>             Aligned_pair;
      //! Representation of an alignment as a sequence of aligned units.
      // typedef std::vector<Aligned_pair>                                     Alignment_type;
      
      // This file
      // typedef std::pair<int, int>                           Aligned_pair;
      // typedef std::pair<Score_type, Aligned_pair>           Seed_pair;
      // typedef std::vector<Seed_pair>                        Seed_type;
      Seed_type buffer;
      for(unsigned i = 0; i < ali.size(); i++){
	// recall that a non aligned unit gets a -1
	if(ali[i].first < 0 || ali[i].second < 0)            continue;
	
	// store the aligned pair
	Aligned_pair alp(ali[i].first, ali[i].second);
	buffer.push_back( std::make_pair(1, alp) );
      }
      // push the buffer if alignment is of sufficient size
      if(buffer.size() >= this->s_min_seed_size)
	this->m_seeds.push_back(buffer);
      return buffer.size();
}


    // added to deal with the case where the initial alignment has less than 4 seeds
    //typedef std::pair<int, int>                           Aligned_pair;
    //typedef std::pair<Score_type, Aligned_pair>           Seed_pair;
    // typedef std::vector<Seed_pair>                        Seed_type;
    template <class StructureType, class ScoreComputer>
    double    T_Seeder_DP_score<StructureType, ScoreComputer>::
    get_random_seeds(const Structure_type& struct_1, const Structure_type& struct_2)
    {
      Seed_type buffer;
      unsigned s1 = struct_1.size(), s2 = struct_2.size();
      unsigned smin = std::min(s1, s2), smax  =  std::max(s1, s2);
      bool smallest_is_first = (s1==smin);
      assert(smin >= this->s_min_seed_size);
      
      for(unsigned k=0; k<this->s_num_random_seeds; k++){
	// one vector of ints for the smallest struct, and also for the biggest one
	std::vector<int> vmin(smin), vmax(smax), vmaxs(smin); // s for sorted
      
	// smallest: fill vector with increasing values
	std::iota(vmin.begin(), vmin.end(), 0);

	// biggest: fill vector with increasing values and shuffle
	// note that we reset the random num generator to have a deterministic behaviour when comparing 2 chains
	// otherwise the result may depend on the nu of calls to random_shuffle before this one
	std::iota(vmax.begin(), vmax.end(), 0); 
	srand(0);
	std::shuffle (vmax.begin(), vmax.end(), std::mt19937(std::random_device()()));
	
	// pick first smin values
	for(unsigned j = 0; j<smin; j++) vmaxs[j] = vmax[j];
	std::sort(vmaxs.begin(), vmaxs.end());

	// create smin pairs 
	// indices:each protein must get its own ones
	for (unsigned j = 0; j < smin; j++){
	  Aligned_pair p;
	  if (smallest_is_first) p = std::make_pair( vmin[j], vmaxs[j] );
	  else p = std::make_pair( vmaxs[j] , vmin[j]);
	    
	  Seed_pair sp = std::make_pair( 1.0, p); 
	  buffer.push_back(sp);
	}

	// Store the random seed
	this->m_seeds.push_back(buffer);
	buffer.clear();
      }
      
      return smin;
    }

    template <class StructureType, class ScoreComputer>
    typename T_Seeder_DP_score<StructureType, ScoreComputer>::
    Score_type
    T_Seeder_DP_score<StructureType, ScoreComputer>::
    operator()(const StructureType& struct_1, const StructureType& struct_2)
    {
      //load the matrix if necessary
      bool load_matrix = std::strcmp(this->s_score_filename.c_str(), "") != 0;
      if(load_matrix)
        this->load_score_matrix(struct_1, struct_2);

      Seed_type score_and_alignment;

      bool load_seed = std::strcmp(this->s_align_filename.c_str(), "") != 0;
      if(load_seed)
        this->load_seed_alignment(struct_1, struct_2, score_and_alignment);

      //do the dynamic programing
      if(!(load_seed && load_matrix))
        {
          this->work(struct_1, struct_2, load_matrix);
          this->get_optimal_alignment(struct_1, struct_2, score_and_alignment);
        }

      //find seeds
      // the score is the alignment 
      // -- seed from DP: score associated to the optimal path (inserted first)
      // -- seed from seq. alignment: num alinged units
      double seeder_score = 0.;
      
      // for large enough alignment: use it
      if (score_and_alignment.size()>= this->s_min_seed_size)
	seeder_score = this->find_seeds(struct_1, struct_2, score_and_alignment);

      // it could be that the alignment was long enough, but did not generate any seed
      // try to find a seed using a sequence alignment; in that case: score = num. units aligned
      if (this->m_seeds.size()==0){
	seeder_score = get_seed_from_sequence_alignment(struct_1, struct_2);
	// nb: using random seed is non deterministic in general: 
	// it depends on where the random generator is
	//seeder_score = get_random_seeds(struct_1, struct_2);
      }

      //dump_buffer(this->m_seeds[0]);//debug: to check values make sense
      //return the score
      return seeder_score;
    };

  }//end namespace CSB

}//end namespace SBL

#endif
