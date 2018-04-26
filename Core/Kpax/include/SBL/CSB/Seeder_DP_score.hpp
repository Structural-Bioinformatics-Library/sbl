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

/** \file Seeder_DP_score.hpp
    \brief Given two structures (as list of cannonized C-alpha paths), compute the scores and find suitable seeds for the iterative aligner.  
   \author F. Cazals and T. Dreyfus and R. Tetley
   \details 
   <b>Namespace</b>: None\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :  None

*/


namespace SBL
{
  namespace CSB
  {

    template <class StructureType, class ScoreComputer>
    class T_Seeder_DP_score;


    /**
       \sbl_add_package_main_class{Seeder_DP_score, T_Seeder_DP_score,

       \details Given two structures, align them using Seeder_DP_score,
       }
    */

    template <class StructureType, class ScoreComputer>
    class T_Seeder_DP_score
    {

    public:

      typedef StructureType                                 Structure_type;

      typedef ScoreComputer                                 Score_computer;

      typedef T_Seeder_DP_score<Structure_type,
                                Score_computer>             Self;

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

      typedef std::vector<DP_direction>                     DP_path;

      struct Trace_back_info
      {
        Aligned_pair DP_index;
        Score_type score_to_end;
        DP_path current_path;
        Score_type num_aligned_pairs;
        Point_2 alignment_point;

        Trace_back_info() {};

        Trace_back_info(Aligned_pair indices, Score_type score, DP_path path,
                        Score_type num, Point_2 point)
          : DP_index(indices),
            score_to_end(score),
            current_path(path),
            num_aligned_pairs(num),
            alignment_point(point)
        {};

      };

      struct DP_matrix_item
      {
        Score_type score;
        Score_type left_score;
        Score_type upper_left_score;
        Score_type upper_score;
        Score_type alignment_size;
        DP_direction opt_direction;
        //used to identify an alignment in the epsilon opt backtrack
        std::string alignment_string;

        DP_matrix_item()
          : score(0),
            left_score(0),
            upper_left_score(0),
            upper_score(0),
            alignment_size(0),
            opt_direction(DP_direction::S),
            alignment_string("S");
        {};
      };

      // typedef std::pair<Score_type, DP_direction>           DP_matrix_item;

      typedef std::vector<DP_matrix_item>                   DP_matrix;

      typedef std::vector<Score_type>                       Score_matrix;

    private:

      //! The matrix containing the K scores
      std::vector<double> m_scores;

      //! The matrix containing all the solutions of the dynamic programming
      DP_matrix m_D;

      //! The seeds
      std::vector<Seed_type> m_seeds;

      //! The pareto front of alignments
      std::set<Point_2> m_pareto_front;

      //! Optimal score
      Score_type m_opt;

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

      // get the (1 - epsilon) OPT alignments
      static double s_epsilon;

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

      inline void get_epsilon_opt_trace_backs(const Structure_type& struct_1, const Structure_type& struct_2, std::vector<DP_path> alignment_paths);

      inline void process_current_point(const Structure_type& struct_1, const Structure_type& struct_2, std::queue<Trace_back_info>& temp_paths);

      inline bool check_if_pareto_point(const Point_2& alignment_point);

      inline void update_pareto_envelope(Point_2 alignment_point);

      //Get gap penalty for the first chain
      inline double get_gap_penalty(unsigned i, const Structure_type& s);

      inline double get_multiplicity(const Canonized_residue& CA_i, const Canonized_residue& CA_j);

      inline void load_score_matrix(const Structure_type& struct_1, const Structure_type& struct_2);

      inline void write_score_matrix(const Structure_type& struct_1, const Structure_type& struct_2);

      inline double find_seeds(const Structure_type& struct_1, const Structure_type& struct_2, const Seed_type& alignment);

      inline void trace_back(const Structure_type& struct_1, const Structure_type& struct_2, const DP_path& trace_back_path, Seed_type& alignment);

      inline void load_seed_alignment(const Structure_type& struct_1, const Structure_type& struct_2, Seed_type& alignment);

      inline void write_distance_histograms(const Structure_type& struct_1, const Structure_type& struct_2);

      //! @}

    }; //end class T_Seeder_DP_score

    //approximate rho, could get more precise version
    template <class StructureType, class ScoreComputer>
    double
    T_Seeder_DP_score<StructureType, ScoreComputer>::
    s_rho = 0.1;

    template <class StructureType, class ScoreComputer>
    double
    T_Seeder_DP_score<StructureType, ScoreComputer>::
    s_score_thr = 0.05;

    //k score matrix filename
    template <class StructureType, class ScoreComputer>
    std::string
    T_Seeder_DP_score<StructureType, ScoreComputer>::
    s_score_filename = "";

    //k score matrix filename
    template <class StructureType, class ScoreComputer>
    std::string
    T_Seeder_DP_score<StructureType, ScoreComputer>::
    s_align_filename = "";

    template <class StructureType, class ScoreComputer>
    double
    T_Seeder_DP_score<StructureType, ScoreComputer>::
    s_id_bias = 1.0;

    template <class StructureType, class ScoreComputer>
    double
    T_Seeder_DP_score<StructureType, ScoreComputer>::
    s_epsilon = 0.0;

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
        ("seeder-seed-alignment", boost::program_options::value<std::string>(&s_align_filename)->default_value(""), "Alignment file")
        ("seeder-epsilon", boost::program_options::value<double>(&s_epsilon)->default_value(0), "Specify epsilon to get seeds which are at epsilon from optimal seed. ");
    }

    template <class StructureType, class ScoreComputer>
    void
    T_Seeder_DP_score<StructureType, ScoreComputer>::
    load_seed_alignment(const Structure_type& struct_1, const Structure_type& struct_2, Seed_type& alignment)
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
          alignment.push_back(std::make_pair(this->m_scores[struct_2.size() * i + j], ij));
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
      bool spatial = !(struct_1.size() > 180 & struct_2.size() > 180);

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

              //regardless of the optimal scenario, we record the scores (edge weights) for the back track
              this->m_D[(struct_2.size() + 1) * i + j].left_score = -P_A_i;
              this->m_D[(struct_2.size() + 1) * i + j].upper_left_score = multiplicity * score_ij;
              this->m_D[(struct_2.size() + 1) * i + j].upper_score = -P_B_j;

              //score scenario, adding the pair ij is the best solution
              if((ij_match >= i_gap) and (ij_match >= j_gap))
                {
                  //update the score
                  this->m_D[(struct_2.size() + 1) * i + j].score = ij_match;
                  //update the backtrace
                  this->m_D[(struct_2.size() + 1) * i + j].opt_direction = DP_direction::UL;
                  //update alignment size
                  this->m_D[(struct_2.size() + 1) * i + j].alignment_size = this->m_D[(struct_2.size() + 1) * (i - 1) + j - 1].alignment_size + 1;
                  //update alignment string
                  this->m_D[(struct_2.size() + 1) * i + j].alignment_string = this->m_D[(struct_2.size() + 1) * (i - 1) + j - 1].alignment_string + "UL";
                }
              //second scenario, adding a gap on chain A is the best solution
              else if ((i_gap >= ij_match) and (i_gap >= j_gap))
                {
                  //update the score
                  this->m_D[(struct_2.size() + 1) * i + j].score = i_gap;
                  //update the backtrace 
                  this->m_D[(struct_2.size() + 1) * i + j].opt_direction = DP_direction::L;
                  //update alignment size
                  this->m_D[(struct_2.size() + 1) * i + j].alignment_size = this->m_D[(struct_2.size() + 1) * i + j - 1].alignment_size;
                  //update alignment string
                  this->m_D[(struct_2.size() + 1) * i + j].alignment_string = this->m_D[(struct_2.size() + 1) * i + j - 1].alignment_string + "L";
                }
              //third scenario, adding a gap on chain B is the best solution
              else
                {
                  //update the score
                  this->m_D[(struct_2.size() + 1) * i + j].score = j_gap;
                  //update the backtrace
                  this->m_D[(struct_2.size() + 1) * i + j].opt_direction = DP_direction::U;
                  //update alignment size
                  this->m_D[(struct_2.size() + 1) * i + j].alignment_size = this->m_D[(struct_2.size() + 1) * (i - 1) + j].alignment_size;
                  //update alignment string
                  this->m_D[(struct_2.size() + 1) * i + j].alignment_string = this->m_D[(struct_2.size() + 1) * (i - 1) + j].alignment_string + "U";
                }
            }
        }
    }

    template <class StructureType, class ScoreComputer>
    bool
    T_Seeder_DP_score<StructureType, ScoreComputer>::
    check_if_pareto_point(const Point_2& alignment_point)
    {
      std::cout << "Investigated point: (" << alignment_point.x() << ", " << alignment_point.y() << ")" << std::endl;
      std::cout << "Test: " << std::endl;
      for(typename std::set<Point_2>::iterator it = this->m_pareto_front.begin(); it != this->m_pareto_front.end(); it++)
        std::cout << std::setprecision(32) << it->x() << " == " << alignment_point.x() << ": " << (it->x() == alignment_point.x()) << std::endl
                  << it->y() << " == " << alignment_point.y() << ": " << (it->y() == alignment_point.y()) << std::endl;
        return this->m_pareto_front.find(alignment_point) != this->m_pareto_front.end();
    };

    template <class StructureType, class ScoreComputer>
    void
    T_Seeder_DP_score<StructureType, ScoreComputer>::
    update_pareto_envelope(Point_2 alignment_point)
    {
      std::set<Point_2> dominated_points;
      //insert the new point
      this->m_pareto_front.insert(alignment_point);
      //process the points from largest x coordinate to smallest
      for(typename std::set<Point_2>::reverse_iterator it = this->m_pareto_front.rbegin();
          it != this->m_pareto_front.rend();
          it++)
        {
          for(typename std::set<Point_2>::reverse_iterator jt = it;
              jt != this->m_pareto_front.rend();
              jt++)
            {
              if(it == jt) continue;
              //if a point that is smaller than the current point (in x coordinates) has
              //a smaller y coordinate
              if(jt->y() < it->y())
                dominated_points.insert(*jt);
            }
        }
      for(typename std::set<Point_2>::iterator it = dominated_points.begin();
          it != dominated_points.end();
          it++)
        this->m_pareto_front.erase(*it);
    };


    template <class StructureType, class ScoreComputer>
    void
    T_Seeder_DP_score<StructureType, ScoreComputer>::
    get_epsilon_opt_trace_backs(const Structure_type& struct_1, const Structure_type& struct_2, std::vector<DP_path> alignment_paths)
    {
      std::queue<Trace_back_info> temp_paths;
      std::set<std::string> processed_alignments; 

      std::size_t i = (this->m_D.size() - 1) / (struct_2.size() + 1);
      std::size_t j = (this->m_D.size() - 1) % (struct_2.size() + 1);

      //get the pareto point associated to the final alignment
      Score_type alignment_size =  this->m_D[(struct_2.size() + 1) * i + j].alignment_size;
      Score_type normalized_score =  this->m_D[(struct_2.size() + 1) * i + j].score / alignment_size;
      this->update_pareto_envelope(Point_2(alignment_size, normalized_score));

      //initialize the stack (final DP point, 0 score to target, 0 num alignment pairs)
      temp_paths.push(Trace_back_info(std::make_pair(i, j), 0, DP_path(), 0, 
                                           Point_2(alignment_size, normalized_score)));

      while(!temp_paths.empty())
        {
          i = temp_paths.front().DP_index.first;
          j = temp_paths.front().DP_index.second;
          // The current alignment is a (1-epsilon) OPT alignment
          if(this->m_D[(struct_2.size() + 1) * i + j].opt_direction == DP_direction::S)
            {
              //record it
              if(temp_paths.front().score_to_end != this->m_opt)
                alignment_paths.push_back(temp_paths.front().current_path);
              temp_paths.pop();
              continue;
            }

          //check the current alignments
          this->process_current_point(struct_1, struct_2, temp_paths);
        }
    }


    template <class StructureType, class ScoreComputer>
    void
    T_Seeder_DP_score<StructureType, ScoreComputer>::
    process_current_point(const Structure_type& struct_1, const Structure_type& struct_2, std::queue<Trace_back_info>& temp_paths,
                          std::set<std::string>& processed_alignments, std::map<std::string, Point_2>& string_to_point_map)
    {
      Trace_back_info current_info = temp_paths.front();
      temp_paths.pop();

      std::size_t i = current_info.DP_index.first;
      std::size_t j = current_info.DP_index.second;
      Score_type current_score = current_info.score_to_end;
      DP_path current_path = current_info.current_path;

      // Check that the current branch isn't dominated
      // if it is do not explore further
      if(!this->check_if_pareto_point(current_info.alignment_point))
        return;

      //      score from source to point [i, j-1]           +   score from [i, j-1] to [i,j]             +          score from [i,j] to end
      Score_type left_score = this->m_D[(struct_2.size() + 1) * i + j - 1].score + this->m_D[(struct_2.size() + 1) * i + j].left_score + current_score;
      //      score from source to point [i-1, j-1]         +   score from [i-1, j-1] to [i,j]             +          score from [i,j] to end
      Score_type upper_left_score = this->m_D[(struct_2.size() + 1) * (i - 1) + j - 1].score + this->m_D[(struct_2.size() + 1) * i + j].upper_left_score + current_score;
      //      score from source to point [i-1, j]         +   score from [i-1, j] to [i,j]             +          score from [i,j] to end
      Score_type upper_score = this->m_D[(struct_2.size() + 1) * (i - 1) + j].score + this->m_D[(struct_2.size() + 1) * i + j].upper_score + current_score;

      //We check the left, upper left and upper quadrants for near optimality
      //Left quadrant: 
      if(left_score >= (1 - Self::s_epsilon) * this->m_opt)
        {
          Aligned_pair next_DP_index = std::make_pair(i, j-1);
          //the alignment length at this stage is the amount of aligned pairs to the target + the length of the optimal alignment from the next DP index
          Score_type alignment_size = this->m_D[(struct_2.size() + 1) * i + j - 1].alignment_size + current_info.num_aligned_pairs;
          Score_type normalized_score = left_score / alignment_size;
          //  at each step we update the score to the target (current_score + added edge)
          Score_type next_score = this->m_D[(struct_2.size() + 1) * i + j].left_score + current_score;
          //update the path
          current_path.push_back(DP_direction::L);
          //update the pareto envelope
          this->update_pareto_envelope(Point_2(alignment_size, normalized_score));
          //We add a temp path in which we store all necessary info
          temp_paths.push(Trace_back_info(next_DP_index, next_score, current_path,
                                          current_info.num_aligned_pairs, Point_2(alignment_size, normalized_score)));
        }

      //Upper left quadrant
      if(upper_left_score  >= (1 - Self::s_epsilon) * this->m_opt)
        {
          Aligned_pair next_DP_index = std::make_pair(i-1, j-1);
          //we add an aligned pair for taking the upper left direction
          Score_type alignment_size = this->m_D[(struct_2.size() + 1) * (i-1) + j-1].alignment_size + current_info.num_aligned_pairs + 1;
          Score_type normalized_score = upper_left_score / alignment_size;
          Score_type next_score = this->m_D[(struct_2.size() + 1) * i + j].upper_left_score + current_score;
          //in this case we add an aligned pair (the increment is done in the constructor below)
          current_path.push_back(DP_direction::UL);
          //update the pareto envelope
          this->update_pareto_envelope(Point_2(alignment_size, normalized_score));
          //We add a temp path in which we store all necessary info
          temp_paths.push(Trace_back_info(next_DP_index, next_score, current_path,
                                          current_info.num_aligned_pairs + 1, Point_2(alignment_size, normalized_score)));
        }

      //Upper quadrant
      if(upper_score >= (1 - Self::s_epsilon) * this->m_opt)
        {
          Aligned_pair next_DP_index = std::make_pair(i-1, j);
          Score_type alignment_size = this->m_D[(struct_2.size() + 1) * (i-1) + j].alignment_size + current_info.num_aligned_pairs;
          Score_type normalized_score = upper_score / alignment_size;
          Score_type next_score = this->m_D[(struct_2.size() + 1) * i + j].upper_score + current_score;
          current_path.push_back(DP_direction::U);
          //update the pareto envelope
          this->update_pareto_envelope(Point_2(alignment_size, normalized_score));
          //We add a temp path in which we store all necessary info
          temp_paths.push(Trace_back_info(next_DP_index, next_score, current_path,
                                          current_info.num_aligned_pairs, Point_2(alignment_size, normalized_score)));
        }

    }

    template <class StructureType, class ScoreComputer>
    void
    T_Seeder_DP_score<StructureType, ScoreComputer>::
    trace_back(const Structure_type& struct_1, const Structure_type& struct_2, const DP_path& trace_back_path, Seed_type& alignment)
    {
      std::size_t i = (this->m_D.size() - 1) / (struct_2.size() + 1);
      std::size_t j = (this->m_D.size() - 1) % (struct_2.size() + 1);

      for(typename DP_path::const_iterator it = trace_back_path.begin();
          it != trace_back_path.end();
          it++)
        {
          if(*it == DP_direction::S) break;
          if(*it == DP_direction::UL)
            {
              //Done in this order because of the way the DP matrix is constructed,
              // index 0 corresponds to the case where we don't take any residue
              // so all the correct indices at a stage are i-1 and j-1
              i--;
              j--;
              double score_ij = this->m_scores[struct_2.size() * i + j];
              Aligned_pair ij = std::make_pair(i, j);
              alignment.push_back(std::make_pair(score_ij, ij));
            }
          if(*it == DP_direction::L)
            {
              j--;
              Aligned_pair gap_j = std::make_pair(-1, j);
              alignment.push_back(std::make_pair(-1, gap_j));
            }
          if(*it == DP_direction::U)
            {
              i--;
              Aligned_pair i_gap = std::make_pair(i, -1);
              alignment.push_back(std::make_pair(-1, i_gap));
            }
        }
    };

    template <class StructureType, class ScoreComputer>
    void
    T_Seeder_DP_score<StructureType, ScoreComputer>::
    get_optimal_alignment(const Structure_type& struct_1, const Structure_type& struct_2, Seed_type& alignment)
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
              alignment.push_back(std::make_pair(score_ij, ij));
            }
          //add a gap in chain A
          else if(this->m_D[(struct_2.size() + 1) * i + j].opt_direction == DP_direction::L)
            {
              j--;
              Aligned_pair gap_j = std::make_pair(-1, j);
              alignment.push_back(std::make_pair(-1, gap_j));
            }
          //add a gap in chain B
          else if(this->m_D[(struct_2.size() + 1) * i + j].opt_direction == DP_direction::U)
            {
              i--;
              Aligned_pair i_gap = std::make_pair(i, -1);
              alignment.push_back(std::make_pair(-1, i_gap));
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

    template <class StructureType, class ScoreComputer>
    double
    T_Seeder_DP_score<StructureType, ScoreComputer>::
    find_seeds(const Structure_type& struct_1, const Structure_type& struct_2, const Seed_type& alignment)
    {
      Seed_type gapless_alignment;
      Seed_type buffer;
      double score = 0;
      for(typename Seed_type::const_iterator it = alignment.begin();
          it != alignment.end();
          it++)
        {
          if(it->first >= this->s_score_thr)
            buffer.push_back(*it);
          else
            {
              if(buffer.size() >= 4)
                this->m_seeds.push_back(buffer);
              buffer.clear();
            }
          if(it->first >= 0)
            {
              gapless_alignment.push_back(*it);
              score += it->first;
            }
        }
      this->m_seeds.push_back(gapless_alignment);
      return score;
    };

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

      std::vector<Seed_type> alignments;

      bool load_seed = std::strcmp(this->s_align_filename.c_str(), "") != 0;
      if(load_seed)
        {
          alignments.push_back(Seed_type());
          this->load_seed_alignment(struct_1, struct_2, alignments.back());
        }

      //do the dynamic programing
      if(!(load_seed && load_matrix))
        {
          this->work(struct_1, struct_2, load_matrix);

          //First get the optimal alignment
          alignments.push_back(Seed_type());
          this->get_optimal_alignment(struct_1, struct_2, alignments.back());

          //if user specified, get the (1-epsilon) OPT alignments
          if(Self::s_epsilon > 0)
            {
              // get all trace back paths
              std::vector<DP_path> alignment_paths;
              this->get_epsilon_opt_trace_backs(struct_1, struct_2, alignment_paths);

              //for all found paths, perform a trace back
              for(typename std::vector<DP_path>::iterator it = alignment_paths.begin();
                  it != alignment_paths.end();
                  it++)
                {
                  alignments.push_back(Seed_type());
                  this->trace_back(struct_1, struct_2, *it, alignments.back());
                }
            }
        }

      //find seeds
      // the score is the alignment score associated to the optimal path (inserted first)
      typename std::vector<Seed_type>::iterator it = alignments.begin();
      double seeder_score = this->find_seeds(struct_1, struct_2, *it);
      it++;
      //get seeds associated to all other alignments
      for(; it != alignments.end(); it++)
        this->find_seeds(struct_1, struct_2, *it);

      std::cout << "Seeder score = " << seeder_score << std::endl;
      //return the score
      return seeder_score;
    };

  }//end namespace CSB

}//end namespace SBL

#endif
