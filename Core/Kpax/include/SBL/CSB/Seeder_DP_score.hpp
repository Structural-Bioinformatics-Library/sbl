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

      typedef typename CGAL::Cartesian<double>::Point_3     Point_3;

      typedef std::pair<int, int>                           Aligned_pair;

      typedef double                                        Score_type;

      typedef std::pair<Score_type, Aligned_pair>           Seed_pair;

      typedef std::vector<Seed_pair>                        Seed_type;

      typedef typename std::vector<Seed_type>::iterator     Seed_iterator;

      //An enum to know in which direction to back track
      // U: Up, L: Left, UL: Upper-left, S:Source
      enum DP_direction {U, L, UL, S};

      typedef std::pair<Score_type, DP_direction>           DP_matrix_item;

      typedef std::vector<DP_matrix_item>                   DP_matrix;

    private:

      //! The matrix containing the K scores
      std::vector<double> m_scores;

      //! The matrix containing all the solutions of the dynamic programming
      DP_matrix m_D;

      //! The seeds
      std::vector<Seed_type> m_seeds;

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

      inline void trace_back(const Structure_type& struct_1, const Structure_type& struct_2, Seed_type& alignment);

      //Get gap penalty for the first chain
      inline double get_gap_penalty(unsigned i, const Structure_type& s);

      inline double get_multiplicity(const Canonized_residue& CA_i, const Canonized_residue& CA_j);

      inline void load_score_matrix(const Structure_type& struct_1, const Structure_type& struct_2);

      inline void write_score_matrix(const Structure_type& struct_1, const Structure_type& struct_2);

      inline double find_seeds(const Structure_type& struct_1, const Structure_type& struct_2, const Seed_type& alignment);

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

    // template <class StructureType, class ScoreComputer>
    // double
    // T_Seeder_DP_score<StructureType, ScoreComputer>::
    // get_gap_penalty_j(unsigned j)
    // {

    //   //if it is the begining of the chain
    //   if(j == 0) return this->s_rho;

    //   //in case of a chain break return 0
    //   if(this->is_chain_break_j(j)) return 0;

    //   SSE_Type sse_j = this->m_sse_map_one[j];
    //   SSE_Type sse_j_minus_1 = this->m_sse_map_one[j - 1];

    //   //gap penalty policy explained in dave ritchie's paper
    //   if(sse_j == sse_j_minus_1)
    //     if(sse_j == SSE_Type::HELIX_TYPE)
    //       return 2 * this->s_rho;
    //     else if(sse_j == SSE_Type::SHEET_TYPE)
    //       return this->s_rho;
    //     else
    //       return this->s_rho / 2;
    //   else
    //     return this->s_rho;
    // };

    // template <class StructureType, class ScoreComputer>
    // void
    // T_Seeder_DP_score<StructureType, ScoreComputer>::
    // initialize_in_built_structures_1(const Structure_type& structure)
    // {
    //   Canonized_residue template_helix, template_strand;
    //   template_helix.set_segment(this->s_helix);
    //   template_strand.set_segment(this->s_strand);

    //   for(typename Structure_type::const_iterator it = structure.begin();
    //       it != structure.end();
    //       it++)
    //     {
    //       //init the point cloud
    //       this->m_point_cloud_1.push_back(Point_3(it->x(), it->y(), it->z()));

    //       //init the SSE map (using Dave Ritchie's template calculation)
    //       //XRT: Later add the option to use PDB registered SSEs.
    //       double helix_score = this->compute_local_score(*it, template_helix, 2);
    //       double strand_score = this->compute_local_score(*it, template_strand, 2);
    //       if(helix_score > strand_score & strand_score > 0.1)
    //         this->m_sse_map_one.push_back(SSE_Type::HELIX_TYPE);
    //       else if (strand_score > helix_score & helix_score > 0.1)
    //         this->m_sse_map_one.push_back(SSE_Type::SHEET_TYPE);
    //       else
    //         this->m_sse_map_one.push_back(SSE_Type::NONE_SSE_TYPE);
    //     }
    // };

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
      this->m_D.assign((struct_1.size() + 1) * (struct_2.size() + 1), std::make_pair(0, DP_direction::S));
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
              double ij_match = this->m_D[(struct_2.size() + 1) * (i - 1) + j - 1].first + multiplicity * score_ij;
              //We add a gap instead of the i-th residue of chain A. The score is then: D[i, j-1] - PAi
              double i_gap = this->m_D[(struct_2.size() + 1) * i + j - 1].first - P_A_i;
              //We add a gap instead of the j-th residue of chain B. The score is then: D[i-1, j] - PBj
              double j_gap = this->m_D[(struct_2.size() + 1) * (i - 1) + j].first - P_B_j;

              //first scenario, adding the pair ij is the best solution
              if((ij_match >= i_gap) and (ij_match >= j_gap))
                {
                  //update the score
                  this->m_D[(struct_2.size() + 1) * i + j].first = ij_match;
                  //update the backtrace
                  this->m_D[(struct_2.size() + 1) * i + j].second = DP_direction::UL;
                }
              //second scenario, adding a gap on chain A is the best solution
              else if ((i_gap >= ij_match) and (i_gap >= j_gap))
                {
                  //update the score
                  this->m_D[(struct_2.size() + 1) * i + j].first = i_gap;
                  //update the backtrace 
                  this->m_D[(struct_2.size() + 1) * i + j].second = DP_direction::L;
                }
              //third scenario, adding a gap on chain B is the best solution
              else
                {
                  //update the score
                  this->m_D[(struct_2.size() + 1) * i + j].first = j_gap;
                  //update the backtrace
                  this->m_D[(struct_2.size() + 1) * i + j].second = DP_direction::U;
                }
            }
        }
    }

    template <class StructureType, class ScoreComputer>
    void
    T_Seeder_DP_score<StructureType, ScoreComputer>::
    trace_back(const Structure_type& struct_1, const Structure_type& struct_2, Seed_type& alignment)
    {

      std::size_t opt = 0;
      for(std::size_t index = 0; index < this->m_D.size(); index++)
        if(this->m_D[index].first > this->m_D[opt].first)
          opt = index;

      std::size_t i = opt / (struct_2.size() + 1);
      std::size_t j = opt % (struct_2.size() + 1);

      while(this->m_D[(struct_2.size() + 1) * i + j].second != DP_direction::S)
        {
          //add the pair ij to the alignment
          if(this->m_D[(struct_2.size() + 1) * i + j].second == DP_direction::UL)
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
          else if(this->m_D[(struct_2.size() + 1) * i + j].second == DP_direction::L)
            {
              j--;
              Aligned_pair gap_j = std::make_pair(-1, j);
              alignment.push_back(std::make_pair(-1, gap_j));
            }
          //add a gap in chain B
          else if(this->m_D[(struct_2.size() + 1) * i + j].second == DP_direction::U)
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
      for(Seed_type::const_iterator it = alignment.begin();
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

      Seed_type alignment;

      bool load_seed = std::strcmp(this->s_align_filename.c_str(), "") != 0;
      if(load_seed)
        this->load_seed_alignment(struct_1, struct_2, alignment);

      //do the dynamic programing
      if(!(load_seed && load_matrix))
        {
          this->work(struct_1, struct_2, load_matrix);
          this->trace_back(struct_1, struct_2, alignment);
        }

      //find seeds
      double seeder_score = this->find_seeds(struct_1, struct_2, alignment);

      std::cout << "Seeder score = " << seeder_score << std::endl;
      //return the score
      return seeder_score;
    };

  }//end namespace CSB

}//end namespace SBL

#endif
