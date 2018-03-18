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
#ifndef _SBL_CSB_KPAX_SEEDER_HPP_
#define _SBL_CSB_KPAX_SEEDER_HPP_

/** \file Kpax_seeder.hpp
    \brief Given two structures (as list of cannonized C-alpha paths), compute the K-scores and find suitable seeds for the iterative aligner.  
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

    template <class StructureType>
    class T_Kpax_seeder;


    /**
       \sbl_add_package_main_class{Kpax_seeder, T_Kpax_seeder,

       \details Given two structures, align them using Kpax_seeder,
       }
    */

    template <class StructureType>
    class T_Kpax_seeder
    {

    public:

      typedef StructureType                                 Structure_type;

      typedef T_Kpax_seeder<Structure_type>                 Self;

      typedef typename Structure_type::value_type           Canonized_residue;

      typedef typename Canonized_residue::Canonized_segment Canonized_segment;

      typedef typename Canonized_residue::SSE_Type          SSE_Type;

      typedef typename CGAL::Cartesian<double>::Point_3     Point_3;

      typedef std::vector<Point_3>                          Point_cloud;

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

      typedef std::map<int, double>                         Parameter_map;

      typedef std::vector<SSE_Type>                         SSE_map;

    private:

      //! The matrix containing the K scores
      std::vector<double> m_K_scores;

      //! The matrix containing all the solutions of the dynamic programming
      DP_matrix m_D;

      //! Contains the sigma parameters with respect to the cannonized Calpha path index
      Parameter_map m_sigmas;

      //! Contains the tau parameters with respect to the cannonized Calpha path index
      Parameter_map m_taus;

      //! Contains the beta parameters with respect to the cannonized Calpha path index
      Parameter_map m_betas;

      //! First structure SSE map
      SSE_map m_sse_map_one;

      //! Second structure SSE map
      SSE_map m_sse_map_two;

      //! The seeds
      std::vector<Seed_type> m_seeds;

      //! First structure as point cloud (for rigid transformations)
      Point_cloud m_point_cloud_1;

      //! Second structure as point cloud (for rigid transformations)
      Point_cloud m_point_cloud_2;

      //! Ponderation for the local score
      static double s_w_l;

      //! Ponderation for the spatial score
      static double s_w_s;

      //! Ponderation for the blosum score
      static double s_w_b;

      //! Gap penalty parameter
      static double s_rho;

      //! Sliding window size
      static int s_n;

      //! Threshold for K score seeds
      static double s_k_thr;

      //! Filename for k score matrix
      static std::string s_k_filename;

      //! Filename for seed alignment
      static std::string s_align_filename;

      //Theoretical helix and strand to check
      static Canonized_segment s_helix;
      static Canonized_segment s_strand;

      // introduce a bias when there is sequence identity
      static double s_k_bias;

      //Use pdb SSE or templates to infer SSE type


      //! @}
      //! \name Constructors
      //! @{

    public:

      //! Default constructor
      inline T_Kpax_seeder();

      //! Default ponderations, custom parameters
      inline T_Kpax_seeder(Parameter_map sigmas, Parameter_map taus);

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

      template <class ParticleCoordinates>
      inline double compute_squared_distance(const ParticleCoordinates& pc1, const ParticleCoordinates& pc2)const;

      inline double compute_local_score(const Canonized_residue& CA_i, const Canonized_residue& CA_j, int n = s_n);

      inline double compute_spatial_score(const Canonized_residue& CA_i, const Canonized_residue& CA_j, int n = s_n);

      inline double compute_blosum_score(const Canonized_residue& CA_i, const Canonized_residue& CA_j);

      inline double compute_K_score(const Canonized_residue& CA_i, const Canonized_residue& CA_j, bool spatial);

      //Init structures necessary for later computations (SSE map and point cloud)
      inline void initialize_in_built_structures_1(const Structure_type& structure);

      inline void initialize_in_built_structures_2(const Structure_type& structure);

      //Get gap penalty for the first chain
      inline double get_gap_penalty_i(unsigned i);

      //Get gap penalty for the second chain
      inline double get_gap_penalty_j(unsigned j);

      //Check for a chain break in the first chain
      inline bool is_chain_break_i(unsigned i);

      //Check for a chain break in the second chain
      inline bool is_chain_break_j(unsigned j);

      inline double get_multiplicity(const Canonized_residue& CA_i, const Canonized_residue& CA_j);

      inline void load_k_score_matrix(const Structure_type& struct_1, const Structure_type& struct_2);

      inline void write_local_distance_matrix(const Structure_type& struct_1, const Structure_type& struct_2);

      inline void write_spatial_distance_matrix(const Structure_type& struct_1, const Structure_type& struct_2);

      inline void write_k_score_matrix(const Structure_type& struct_1, const Structure_type& struct_2);

      inline double find_seeds(const Structure_type& struct_1, const Structure_type& struct_2, const Seed_type& alignment);

      inline void load_seed_alignment(const Structure_type& struct_1, const Structure_type& struct_2, Seed_type& alignment);

      inline void write_distance_histograms(const Structure_type& struct_1, const Structure_type& struct_2);

      //! @}

    }; //end class T_Kpax_seeder

    template <class StructureType>
    int
    T_Kpax_seeder<StructureType>::
    s_n = 3;

    template <class StructureType>
    typename T_Kpax_seeder<StructureType>::Canonized_segment
    T_Kpax_seeder<StructureType>::
    s_strand = {
      {-2, Point_3(4.12383, 0.230488, 5.38752)},
      {-1, Point_3(3.28553, -0.664512, 1.79051)},
      {1, Point_3(-0.922124, -1.10046, -3.51854)},
      {2, Point_3(-4.11275, -0.237963, -5.39573)}
    };

    template <class StructureType>
    typename T_Kpax_seeder<StructureType>::Canonized_segment
    T_Kpax_seeder<StructureType>::
    s_helix = {
      {-2, Point_3(4.66262, 2.68212, -0.480047)},
      {-1, Point_3(3.63558, -0.734227, 0.830437)},
      {1, Point_3(0.978633, 1.04936, -3.51908)},
      {2, CGAL::Cartesian<double>::Point_3(2.96297, -2.16038, -3.96341)}
    };

    //local ponderation
    template <class StructureType>
    double
    T_Kpax_seeder<StructureType>::
    s_w_l = 0.5;

    //spatial ponderation
    template <class StructureType>
    double
    T_Kpax_seeder<StructureType>::
    s_w_s = 0.5;

    //blossum ponderation
    template <class StructureType>
    double
    T_Kpax_seeder<StructureType>::
    s_w_b = 0;

    //approximate rho, could get more precise version
    template <class StructureType>
    double
    T_Kpax_seeder<StructureType>::
    s_rho = 0.1;

    template <class StructureType>
    double
    T_Kpax_seeder<StructureType>::
    s_k_thr = 0.05;

    //k score matrix filename
    template <class StructureType>
    std::string
    T_Kpax_seeder<StructureType>::
    s_k_filename = "";

    //k score matrix filename
    template <class StructureType>
    std::string
    T_Kpax_seeder<StructureType>::
    s_align_filename = "";

    //approximate rho, could get more precise version
    template <class StructureType>
    double
    T_Kpax_seeder<StructureType>::
    s_k_bias = 1.0;

    //Implementation
    template <class StructureType>
    T_Kpax_seeder<StructureType>::
    T_Kpax_seeder()
    {
      //default sigmas
      // this->m_sigmas = {
      //   {-3 , 5.74},
      //   {-2 , 3.54},
      //   {-1 , 1.03},
      //   {0 , 0},
      //   {1 , 1.46},
      //   {2 , 3.72},
      //   {3 , 5.52}
      // };

      //default taus
      // this->m_taus = {
      //   {-3 , 5.58},
      //   {-2 , 3.93},
      //   {-1 , 2.17},
      //   {0 , 0},
      //   {1 , 2.43},
      //   {2 , 4.13},
      //   {3 , 5.74}
      // };

      this->m_sigmas = {
        {-3 , 5.414},
        {-2 , 3.557},
        {-1 , 1.023},
        {0 , 0},
        {1 , 1.431},
        {2 , 3.68},
        {3 , 5.487}
      };

      //default taus
      this->m_taus = {
        {-3 , 5.595},
        {-2 , 3.953},
        {-1 , 2.174},
        {0 , 0},
        {1 , 2.416},
        {2 , 4.101},
        {3 , 5.713}
      };

      //default betas
      this->m_betas = {
        {-3 , 1},
        {-2 , 1},
        {-1 , 1},
        {0 , 1},
        {1 , 1},
        {2 , 1},
        {3 , 1}

      };

    };

    template <class StructureType>
    T_Kpax_seeder<StructureType>::
    T_Kpax_seeder(Parameter_map sigmas, Parameter_map taus) : m_sigmas(sigmas), m_taus(taus)
    {
      //default betas
      this->m_betas = {
        {-3 , 1},
        {-2 , 1},
        {-1 , 1},
        {0 , 1},
        {1 , 1},
        {2 , 1},
        {3 , 1}
      };

    };

    template <class StructureType>
    void
    T_Kpax_seeder<StructureType>::
    add_options(boost::program_options::options_description& options)
    {
      options.add_options()
        ("kpax-local-weight", boost::program_options::value<double>(&s_w_l)->default_value(0.5), "Local score ponderation")
        ("kpax-spatial-weight", boost::program_options::value<double>(&s_w_s)->default_value(0.5), "Spatial score ponderation")
        ("kpax-blossum-weight", boost::program_options::value<double>(&s_w_b)->default_value(0.0), "Blossum score ponderation")
        ("kpax-gap-penalty", boost::program_options::value<double>(&s_rho)->default_value(0.1), "Gap penalty")
        ("kpax-k-thr", boost::program_options::value<double>(&s_k_thr)->default_value(0.05), "K score threshold to select seeds")
        ("kpax-k-bias", boost::program_options::value<double>(&s_k_bias)->default_value(1.0), "K score multiplicity bias when there is sequence identity")
        ("kpax-k-matrix", boost::program_options::value<std::string>(&s_k_filename)->default_value(""), "K score matrix file")
        ("kpax-seed-alignment", boost::program_options::value<std::string>(&s_align_filename)->default_value(""), "Alignment file");
    }

    template <class StructureType>
    void
    T_Kpax_seeder<StructureType>::
    load_seed_alignment(const Structure_type& struct_1, const Structure_type& struct_2, Seed_type& alignment)
    {
      assert(!this->m_K_scores.empty());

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
          alignment.push_back(std::make_pair(this->m_K_scores[struct_2.size() * i + j], ij));
        }
    }


    template <class StructureType>
    void
    T_Kpax_seeder<StructureType>::
    load_k_score_matrix(const Structure_type& struct_1, const Structure_type& struct_2)
    {
      //initialize the k score matrix
      this->m_K_scores.assign(struct_1.size() * struct_2.size(), 0);

      //read the file
      std::ifstream matrix(this->s_k_filename.c_str());
      std::string line;
      while(std::getline(matrix, line))
        {
          std::stringstream ss(line);
          unsigned i, j;
          double k_score;
          ss >> i;
          ss >> j;
          ss >> k_score;
          //the matrix files are indexed from 1 to n in Dave's output files...
          i--;
          j--;
          this->m_K_scores[struct_2.size() * i + j] = k_score;
        }
    }

    template <class StructureType>
    template <class ParticleCoordinates>
    double
    T_Kpax_seeder<StructureType>::
    compute_squared_distance(const ParticleCoordinates& pc1, const ParticleCoordinates& pc2)const 
    {
      return (pc1[0] - pc2[0]) * (pc1[0] - pc2[0]) + (pc1[1] - pc2[1]) * (pc1[1] - pc2[1]) + (pc1[2] - pc2[2]) * (pc1[2] - pc2[2]);
    };

    //XRT: TEST
    template <class StructureType>
    double
    T_Kpax_seeder<StructureType>::
    get_multiplicity(const Canonized_residue& CA_i, const Canonized_residue& CA_j)
    {
      std::set<int> range_i = CA_i.get_segment_range();
      std::set<int> range_j = CA_j.get_segment_range();
      std::vector<int> intersection;
      std::set_intersection(range_i.begin(), range_i.end(),
                            range_j.begin(), range_j.end(),
                            std::back_inserter(intersection));
      if(intersection.size() == 0)
        return -1;
      return 6.0 / intersection.size();
    };

    template <class StructureType>
    double
    T_Kpax_seeder<StructureType>::
    compute_local_score(const Canonized_residue& CA_i, const Canonized_residue& CA_j, int n)
    {
      double exponent = 0;
      double multiplicity = this->get_multiplicity(CA_i, CA_j);
      if(multiplicity < 0)
        return 0;
      for(int k = -this->s_n; k <= this->s_n; k++)
        {
          if (k == 0) continue;

          //To handle borders:
          if (!CA_i.is_in_segment(k) | !CA_j.is_in_segment(k))
            continue;

          double squared_distance = CGAL::squared_distance(CA_i[k], CA_j[k]);
          //double squared_distance = compute_squared_distance(CA_i[k], CA_j[k]);

          double segment_score = (this->m_betas[k] * squared_distance) / (4 * this->m_sigmas[k] * this->m_sigmas[k]);
          exponent += multiplicity * (this->m_betas[k] * squared_distance) / (4 * this->m_sigmas[k] * this->m_sigmas[k]);
        }
      return std::exp(-exponent);
    };


    template <class StructureType>
    double
    T_Kpax_seeder<StructureType>::
    compute_spatial_score(const Canonized_residue& CA_i, const Canonized_residue& CA_j, int n)
    {
      double exponent = 0;
      double multiplicity = this->get_multiplicity(CA_i, CA_j);
      if(multiplicity < 0)
        return 0;
      for(int k = -this->s_n; k <= this->s_n; k++)
        {
          if(k == 0) continue;

          //To handle borders:
          if (!CA_i.is_in_segment(k) | !CA_j.is_in_segment(k))
            continue;

          double squared_distance = CGAL::squared_distance(CA_i.get_virtual_atom(k), CA_j.get_virtual_atom(k));
          //double squared_distance = compute_squared_distance(CA_i.get_virtual_atom(k), CA_j.get_virtual_atom(k));
          exponent += multiplicity * (this->m_betas[k] * squared_distance) / (4 * this->m_taus[k] * this->m_taus[k]); 
        }
      return std::exp(-exponent);
    };

    template <class StructureType>
    double
    T_Kpax_seeder<StructureType>::
    compute_blosum_score(const Canonized_residue& CA_i, const Canonized_residue& CA_j)
    {
      //XRT:: TO BE IMPLEMENTED (IN HIS PAPER DAVE RITCHIE USES W_B = 0 AS DEFAULT)
      return 0;
    };

    template <class StructureType>
    double
    T_Kpax_seeder<StructureType>::
    compute_K_score(const Canonized_residue& CA_i, const Canonized_residue& CA_j, bool spatial)
    {
      double K_ij_local = this->compute_local_score(CA_i, CA_j);
      double K_ij_spatial = this->compute_spatial_score(CA_i, CA_j);
      double K_ij_blossum = this->compute_blosum_score(CA_i, CA_j);

      if(spatial)
        return this->s_w_l * K_ij_local + this->s_w_s * K_ij_spatial + this->s_w_b * K_ij_blossum;
      else
        return K_ij_local;
    };


    template <class StructureType>
    bool
    T_Kpax_seeder<StructureType>::
    is_chain_break_i(unsigned i)
    {
      return CGAL::sqrt(CGAL::squared_distance(this->m_point_cloud_1[i], this->m_point_cloud_1[i-1])) > (1.5 * 3.8);
    }

    template <class StructureType>
    bool
    T_Kpax_seeder<StructureType>::
    is_chain_break_j(unsigned j)
    {
      return CGAL::sqrt(CGAL::squared_distance(this->m_point_cloud_2[j], this->m_point_cloud_2[j-1])) > (1.5 * 3.8);
    }

    template <class StructureType>
    double
    T_Kpax_seeder<StructureType>::
    get_gap_penalty_i(unsigned i)
    {

      //if it is the begining of the chain
      if(i == 0) return this->s_rho;

      //in case of a chain break return 0
      if(this->is_chain_break_i(i)) return 0;

      SSE_Type sse_i = this->m_sse_map_one[i];
      SSE_Type sse_i_minus_1 = this->m_sse_map_one[i - 1];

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

    template <class StructureType>
    double
    T_Kpax_seeder<StructureType>::
    get_gap_penalty_j(unsigned j)
    {

      //if it is the begining of the chain
      if(j == 0) return this->s_rho;

      //in case of a chain break return 0
      if(this->is_chain_break_j(j)) return 0;

      SSE_Type sse_j = this->m_sse_map_one[j];
      SSE_Type sse_j_minus_1 = this->m_sse_map_one[j - 1];

      //gap penalty policy explained in dave ritchie's paper
      if(sse_j == sse_j_minus_1)
        if(sse_j == SSE_Type::HELIX_TYPE)
          return 2 * this->s_rho;
        else if(sse_j == SSE_Type::SHEET_TYPE)
          return this->s_rho;
        else
          return this->s_rho / 2;
      else
        return this->s_rho;
    };

    template <class StructureType>
    void
    T_Kpax_seeder<StructureType>::
    initialize_in_built_structures_1(const Structure_type& structure)
    {
      Canonized_residue template_helix, template_strand;
      template_helix.set_segment(this->s_helix);
      template_strand.set_segment(this->s_strand);

      for(typename Structure_type::const_iterator it = structure.begin();
          it != structure.end();
          it++)
        {
          //init the point cloud
          this->m_point_cloud_1.push_back(Point_3(it->x(), it->y(), it->z()));

          //init the SSE map (using Dave Ritchie's template calculation)
          //XRT: Later add the option to use PDB registered SSEs.
          double helix_score = this->compute_local_score(*it, template_helix, 2);
          double strand_score = this->compute_local_score(*it, template_strand, 2);
          if(helix_score > strand_score & strand_score > 0.1)
            this->m_sse_map_one.push_back(SSE_Type::HELIX_TYPE);
          else if (strand_score > helix_score & helix_score > 0.1)
            this->m_sse_map_one.push_back(SSE_Type::SHEET_TYPE);
          else
            this->m_sse_map_one.push_back(SSE_Type::NONE_SSE_TYPE);
        }
    };

    template <class StructureType>
    void
    T_Kpax_seeder<StructureType>::
    initialize_in_built_structures_2(const Structure_type& structure)
    {
      Canonized_residue template_helix, template_strand;
      template_helix.set_segment(this->s_helix);
      template_strand.set_segment(this->s_strand);

      for(typename Structure_type::const_iterator it = structure.begin();
          it != structure.end();
          it++)
        {
          //init the point cloud
          this->m_point_cloud_2.push_back(Point_3(it->x(), it->y(), it->z()));

          //init the SSE map (using Dave Ritchie's template calculation)
          //XRT: Later add the option to use PDB registered SSEs.
          double helix_score = this->compute_local_score(*it, template_helix, 2);
          double strand_score = this->compute_local_score(*it, template_strand, 2);
          if(helix_score > strand_score & strand_score > 0.1)
            this->m_sse_map_two.push_back(SSE_Type::HELIX_TYPE);
          else if (strand_score > helix_score & helix_score > 0.1)
            this->m_sse_map_two.push_back(SSE_Type::SHEET_TYPE);
          else
            this->m_sse_map_two.push_back(SSE_Type::NONE_SSE_TYPE);
        }
    };

    template <class StructureType>
    void
    T_Kpax_seeder<StructureType>::
    write_k_score_matrix(const Structure_type& struct_1, const Structure_type& struct_2)
    {
      assert(!this->m_K_scores.empty());
      std::ofstream out("K_score.csv");
      for(unsigned i = 0; i < struct_1.size(); i++)
        out << "," << i;
      out << std::endl;
      for(unsigned j = 0; j < struct_2.size(); j++)
        {
          std::stringstream ss;
          ss << j;
          for(unsigned i = 0; i < struct_1.size(); i++)
            {
              double K_ij = this->m_K_scores[struct_2.size() * i + j];
              ss << "," << std::setprecision(6) << std::fixed << K_ij;
            }
          out << ss.str() << std::endl;
        }
      out.close();
    }

    template <class StructureType>
    void
    T_Kpax_seeder<StructureType>::
    write_local_distance_matrix(const Structure_type& struct_1, const Structure_type& struct_2)
    {
      std::ofstream out("local_score.csv");
      for(unsigned i = 0; i < struct_1.size(); i++)
        out << "," << i;
      out << std::endl;
      for(unsigned j = 0; j < struct_2.size(); j++)
        {
          std::stringstream ss;
          ss << j;
          for(unsigned i = 0; i < struct_1.size(); i++)
            {
              const Canonized_residue& CA_i = struct_1[i];
              const Canonized_residue& CA_j = struct_2[j];
              double K_ij_local = this->compute_local_score(CA_i, CA_j);
              ss << "," << std::setprecision(6) << std::fixed << K_ij_local;
            }
          out << ss.str() << std::endl;
        }
      out.close();
    }

    template <class StructureType>
    void
    T_Kpax_seeder<StructureType>::
    write_spatial_distance_matrix(const Structure_type& struct_1, const Structure_type& struct_2)
    {
      std::ofstream out("spatial_score.csv");
      for(unsigned i = 0; i < struct_1.size(); i++)
        out << "," << i;
      out << std::endl;
      for(unsigned j = 0; j < struct_2.size(); j++)
        {
          std::stringstream ss;
          ss << j;
          for(unsigned i = 0; i < struct_1.size(); i++)
            {
              const Canonized_residue& CA_i = struct_1[i];
              const Canonized_residue& CA_j = struct_2[j];
              double K_ij_spatial = this->compute_spatial_score(CA_i, CA_j);
              ss << "," << std::setprecision(6) << std::fixed << K_ij_spatial;
            }
          out << ss.str() << std::endl;
        }
      out.close();
    }

    template <class StructureType>
    void
    T_Kpax_seeder<StructureType>::
    work(const Structure_type& struct_1, const Structure_type& struct_2, bool matrix_loaded)
    {
      //Index 0 represents the case where no residue is taken from the corresponding chain
      //So in the following we substract one to each index to access residues in the structures
      this->m_D.assign((struct_1.size() + 1) * (struct_2.size() + 1), std::make_pair(0, DP_direction::S));
      if(!matrix_loaded)
        this->m_K_scores.assign(struct_1.size() * struct_2.size(), 0);

      bool spatial = !(struct_1.size() > 180 & struct_2.size() > 180);

      for(unsigned i = 1; i < struct_1.size() + 1; i++)
        {
          for(unsigned j = 1; j < struct_2.size() + 1; j++)
            {
              //gap extension for residue i of chain A
              double P_A_i = this->get_gap_penalty_i(i-1);;
              //gap extension for residue j of chain B
              double P_B_j = this->get_gap_penalty_j(j-1);
              //K score
              double K_ij = this->m_K_scores[struct_2.size() * (i - 1) + j - 1];
              if(!matrix_loaded)
                {
                  //If the matrix is not loaded, compute and update the k_scores
                  K_ij = this->compute_K_score(struct_1[i-1], struct_2[j-1], spatial);
                  this->m_K_scores[struct_2.size() * (i - 1) + j - 1] = K_ij;
                }

              //If we are comparing identical residues, we boost the contribution of the K score
              double multiplicity = 1;
              if(struct_1[i-1].residue_name().compare(struct_2[j-1].residue_name()) == 0)
                multiplicity = this->s_k_bias;


              //In the scenario where i and j are matched, the score will be D[i-1, j-1] + Kij
              // Note that we linearize the matrix so that D[i, j] = D[i * (chain B size) + j]
              double ij_match = this->m_D[(struct_2.size() + 1) * (i - 1) + j - 1].first + multiplicity * K_ij;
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

    template <class StructureType>
    void
    T_Kpax_seeder<StructureType>::
    trace_back(const Structure_type& struct_1, const Structure_type& struct_2, Seed_type& alignment)
    {
      // std::size_t i = struct_1.size();
      // std::size_t j = struct_2.size();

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
              double K_ij = this->m_K_scores[struct_2.size() * i + j];
              Aligned_pair ij = std::make_pair(i, j);
              alignment.push_back(std::make_pair(K_ij, ij));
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

    template <class StructureType>
    void
    T_Kpax_seeder<StructureType>::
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

    template <class StructureType>
    double
    T_Kpax_seeder<StructureType>::
    find_seeds(const Structure_type& struct_1, const Structure_type& struct_2, const Seed_type& alignment)
    {
      Seed_type gapless_alignment;
      Seed_type buffer;
      double K_score = 0;
      for(Seed_type::const_iterator it = alignment.begin();
          it != alignment.end();
          it++)
        {
          if(it->first >= this->s_k_thr)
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
              K_score += it->first;
            }
        }
      this->m_seeds.push_back(gapless_alignment);
      return K_score;
    };

    template <class StructureType>
    typename T_Kpax_seeder<StructureType>::
    Score_type
    T_Kpax_seeder<StructureType>::
    operator()(const StructureType& struct_1, const StructureType& struct_2)
    {

      // this->write_distance_histograms(struct_1, struct_2);
      // std::exit(0);

      //INIT
      this->initialize_in_built_structures_1(struct_1);
      this->initialize_in_built_structures_2(struct_2);

      //load the matrix if necessary
      bool load_matrix = std::strcmp(this->s_k_filename.c_str(), "") != 0;
      if(load_matrix)
        this->load_k_score_matrix(struct_1, struct_2);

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

      //debug
      this->write_k_score_matrix(struct_1, struct_2);
      this->write_local_distance_matrix(struct_1, struct_2);
      this->write_spatial_distance_matrix(struct_1, struct_2);

      //find seeds
      double K_score = this->find_seeds(struct_1, struct_2, alignment);

      std::cout << "K score = " << K_score << std::endl;
      //return the score
      return K_score;
    };

  }//end namespace CSB

}//end namespace SBL

#endif
