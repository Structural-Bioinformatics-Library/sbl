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
#ifndef _SBL_CSB_KPAX_HPP_
#define _SBL_CSB_KPAX_HPP_

/** \file Kpax.hpp
    \brief Given two structures (as list of cannonized C-alpha paths), align them using the Kpax algorithm from D. Ritchie (add ref).  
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


namespace SBL
{
  namespace CSB
  {

    template <class StructureType>
    class T_Kpax;


    /**
       \sbl_add_package_main_class{Kpax, T_Kpax,
       
       \details Given two structures, align them using Kpax,
       }
    */

    template <class StructureType>
    class T_Kpax
    {

    public:

      typedef StructureType                                 Structure_type;

      typedef T_Kpax<Structure_type>                        Self;

      typedef typename Structure_type::value_type           Canonized_residue;

      typedef typename Canonized_residue::Canonized_segment Canonized_segment;

      typedef typename Canonized_residue::SSE_Type          SSE_Type;

      typedef typename CGAL::Cartesian<double>::Point_3     Point_3;

      typedef std::pair<int, int>                           Aligned_pair;

      typedef std::vector<Aligned_pair>                     Alignment_type;

      typedef double                                        Score_type;

      typedef std::pair<Score_type, Alignment_type>         DP_matrix_item;

      typedef std::vector<DP_matrix_item>                   DP_matrix;

      typedef std::map<int, double>                         Parameter_map;

      typedef std::vector<SSE_Type>                         SSE_map;

      typedef std::vector<Point_3>                          Point_cloud;

    private:

      //! The matrix containing all the solutions of the dynamic programming
      DP_matrix m_D;

      //! Contains the sigma parameters with respect to the cannonized Calpha path index
      Parameter_map m_sigmas;

      //! Contains the tau parameters with respect to the cannonized Calpha path index
      Parameter_map m_taus;

      //! Contains the beta parameters with respect to the cannonized Calpha path index
      Parameter_map m_betas;

      //! Ponderation for the local score
      double m_w_l;

      //! Ponderation for the spatial score
      double m_w_s;

      //! Ponderation for the blosum score
      double m_w_b;

      //! Gap penalty parameter
      double m_rho;

      //! Sliding window size
      int m_n;

      //! First structure SSE map
      SSE_map m_sse_map_one;

      //! Second structure SSE map
      SSE_map m_sse_map_two;

      //! First structure as point cloud (for rigid transformations)
      Point_cloud m_point_cloud_1;

      //! Second structure as point cloud (for rigid transformations)
      Point_cloud m_point_cloud_2;

      //Theoretical helix and strand to check
      static Canonized_segment s_helix;
      static Canonized_segment s_strand;

      //Use pdb SSE or templates to infer SSE type


      //! @}
      //! \name Constructors
      //! @{

    public:

      //! Default constructor
      inline T_Kpax();

      //! Default parameters, custom ponderations
      inline T_Kpax(double w_l, double w_s, double w_b);

      //! Default ponderations, custom parameters
      inline T_Kpax(Parameter_map sigmas, Parameter_map taus);

      //! Custom parameters, custom ponderations
      inline T_Kpax(Parameter_map sigmas, Parameter_map taus, double w_l, double w_s, double w_b);

      //! @}
      //! \name Internal public methods
      //! @{

    public:

      template <class OutputIterator>
      inline Score_type operator()(const Structure_type& struct_1, const Structure_type& struct_2, OutputIterator out);

      static inline void add_options(boost::program_options::options_description& options) {};
    

      //! @}
      //! \name Internal private methods
      //! @{

    private:

      inline void work(const Structure_type& structure_one, const Structure_type& structure_two);

      template <class ParticleCoordinates>
      inline double compute_squared_distance(const ParticleCoordinates& pc1, const ParticleCoordinates& pc2)const;

      inline double compute_local_score(const Canonized_residue& CA_i, const Canonized_residue& CA_j);

      inline double compute_spatial_score(const Canonized_residue& CA_i, const Canonized_residue& CA_j);

      inline double compute_blosum_score(const Canonized_residue& CA_i, const Canonized_residue& CA_j);

      inline double compute_Kpax_score(const Canonized_residue& CA_i, const Canonized_residue& CA_j);

      //Init structures necessary for later computations (SSE map and point cloud)
      inline void initialize_in_built_structures_1(const Structure_type& structure);

      inline void initialize_in_built_structures_2(const Structure_type& structure);

      //Get gap penalty for the first chain
      inline double get_gap_penalty_i(unsigned i);

      //Get gap penalty for the second chain
      inline double get_gap_penalty_j(unsigned j);

      //OLD VERSION. DELETE ONCE TESTED
      // inline double get_gap_penalty(const Canonized_residue& CA_i, const Canonized_residue& CA_i_minus_one);

      inline double get_multiplicity(const Canonized_residue& CA_i, const Canonized_residue& CA_j);

      inline void write_local_distance_matrix(const Structure_type& struct_1, const Structure_type& struct_2);

      inline void write_spatial_distance_matrix(const Structure_type& struct_1, const Structure_type& struct_2);

      //! @}

    }; //end class T_Kpax

    template <class StructureType>
    typename T_Kpax<StructureType>::Canonized_segment
    T_Kpax<StructureType>::
    s_strand = {
      {-2, Point_3(4.12383, 0.230488, 5.38752)},
      {-1, Point_3(3.28553, -0.664512, 1.79051)},
      {1, Point_3(-0.922124, -1.10046, -3.51854)},
      {2, Point_3(-4.11275, -0.237963, -5.39573)}
    };

    template <class StructureType>
    typename T_Kpax<StructureType>::Canonized_segment
    T_Kpax<StructureType>::
    s_helix = {
      {-2, Point_3(4.66262, 2.68212, -0.480047)},
      {-1, Point_3(3.63558, -0.734227, 0.830437)},
      {1, Point_3(0.978633, 1.04936, -3.51908)},
      {2, CGAL::Cartesian<double>::Point_3(2.96297, -2.16038, -3.96341)}
    };

    //Implementation
    template <class StructureType>
    T_Kpax<StructureType>::
    T_Kpax()
    {
      //default sigmas
      this->m_sigmas = {
        {-3 , 5.74},
        {-2 , 3.54},
        {-1 , 1.03},
        {0 , 0},
        {1 , 1.46},
        {2 , 3.72},
        {3 , 5.52}
      };

      //default taus
      this->m_taus = {
        {-3 , 5.58},
        {-2 , 3.93},
        {-1 , 2.17},
        {0 , 0},
        {1 , 2.43},
        {2 , 4.13},
        {3 , 5.74}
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

      //local ponderation
      this->m_w_l = 0.5;

      //spatial ponderation
      this->m_w_s = 0.5;

      //blossum ponderation
      this->m_w_b = 0;

      //approximate rho, could get more precise version
      this->m_rho = 0.1;

      //window size
      this->m_n = 3;
    };

    template <class StructureType>
    T_Kpax<StructureType>::
    T_Kpax(double w_l, double w_s, double w_b) : m_w_l(w_l), m_w_s(w_s), m_w_b(w_b)
    {
      //default sigmas
      this->m_sigmas = {
        {-3 , 5.74},
        {-2 , 3.54},
        {-1 , 1.03},
        {0 , 0},
        {1 , 1.46},
        {2 , 3.72},
        {3 , 5.52}
      };

      //default taus
      this->m_taus = {
        {-3 , 5.58},
        {-2 , 3.93},
        {-1 , 2.17},
        {0 , 0},
        {1 , 2.43},
        {2 , 4.13},
        {3 , 5.74}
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

      //approximate rho, could get more precise version
      this->m_rho = 0.1;

      //window size
      this->m_n = 3;
    };

    template <class StructureType>
    T_Kpax<StructureType>::
    T_Kpax(Parameter_map sigmas, Parameter_map taus) : m_sigmas(sigmas), m_taus(taus)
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

      //local ponderation
      this->m_w_l = 0.5;

      //spatial ponderation
      this->m_w_s = 0.5;

      //blossum ponderation
      this->m_w_b = 0;

      //approximate rho, could get more precise version
      this->m_rho = 0.1;

      //window size
      this->m_n = 3;
    };

    template <class StructureType>
    T_Kpax<StructureType>::
    T_Kpax(Parameter_map sigmas, Parameter_map taus, double w_l, double w_s, double w_b) : m_sigmas(sigmas), m_taus(taus), m_w_l(w_l), m_w_s(w_s), m_w_b(w_b)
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

      //approximate rho, could get more precise version
      this->m_rho = 0.1;

      //window size
      this->m_n = 3;
    };


    template <class StructureType>
    template <class ParticleCoordinates>
    double
    T_Kpax<StructureType>::
    compute_squared_distance(const ParticleCoordinates& pc1, const ParticleCoordinates& pc2)const 
    {
      return (pc1[0] - pc2[0]) * (pc1[0] - pc2[0]) + (pc1[1] - pc2[1]) * (pc1[1] - pc2[1]) + (pc1[2] - pc2[2]) * (pc1[2] - pc2[2]);
    };

    template <class StructureType>
    double
    T_Kpax<StructureType>::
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
    T_Kpax<StructureType>::
    compute_local_score(const Canonized_residue& CA_i, const Canonized_residue& CA_j)
    {
      double exponent = 0;
      double multiplicity = this->get_multiplicity(CA_i, CA_j);
      if(multiplicity < 0)
        return 0;
      for(int k = -this->m_n; k <= this->m_n; k++)
        {
          if (k == 0) continue;

          //To handle borders:
          if (!CA_i.is_in_segment(k) | !CA_j.is_in_segment(k))
            continue;

          double squared_distance = CGAL::squared_distance(CA_i[k], CA_j[k]);
          //double squared_distance = compute_squared_distance(CA_i[k], CA_j[k]);
          exponent += multiplicity * (this->m_betas[k] * squared_distance) / (4 * this->m_sigmas[k] * this->m_sigmas[k]);
        }
      return std::exp(-exponent);
    };

    template <class StructureType>
    double
    T_Kpax<StructureType>::
    compute_spatial_score(const Canonized_residue& CA_i, const Canonized_residue& CA_j)
    {
      double exponent = 0;
      double multiplicity = this->get_multiplicity(CA_i, CA_j);
      if(multiplicity < 0)
        return 0;
      for(int k = -this->m_n; k <= this->m_n; k++)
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
    T_Kpax<StructureType>::
    compute_blosum_score(const Canonized_residue& CA_i, const Canonized_residue& CA_j)
    {
      //XRT:: TO BE IMPLEMENTED (IN HIS PAPER DAVE RITCHIE USES W_B = 0 AS DEFAULT)
      return 0;
    };

    template <class StructureType>
    double
    T_Kpax<StructureType>::
    compute_Kpax_score(const Canonized_residue& CA_i, const Canonized_residue& CA_j)
    {
      double K_ij_local = this->compute_local_score(CA_i, CA_j);
      double K_ij_spatial = this->compute_spatial_score(CA_i, CA_j);
      double K_ij_blossum = this->compute_blosum_score(CA_i, CA_j);

      return this->m_w_l * K_ij_local + this->m_w_s * K_ij_spatial + this->m_w_b * K_ij_blossum;
    };


    template <class StructureType>
    double
    T_Kpax<StructureType>::
    get_gap_penalty_i(unsigned i)
    {
      assert(i >0 & i < this->m_sse_map_one.size());
      SSE_Type sse_i = this->m_sse_map_one[i];
      SSE_Type sse_i_minus_1 = this->m_sse_map_one[i - 1];

      //gap penalty policy explained in dave ritchie's paper
      if(sse_i == sse_i_minus_1)
        if(sse_i == SSE_Type::HELIX_TYPE)
          return 2 * this->m_rho;
        else if(sse_i == SSE_Type::SHEET_TYPE)
          return this->m_rho;
        else
          return this->m_rho / 2;
      else
        return this->m_rho;
    };

    template <class StructureType>
    double
    T_Kpax<StructureType>::
    get_gap_penalty_j(unsigned j)
    {
      assert(j > 0 & j < this->m_sse_map_two.size());
      SSE_Type sse_j = this->m_sse_map_one[j];
      SSE_Type sse_j_minus_1 = this->m_sse_map_one[j - 1];

      //gap penalty policy explained in dave ritchie's paper
      if(sse_j == sse_j_minus_1)
        if(sse_j == SSE_Type::HELIX_TYPE)
          return 2 * this->m_rho;
        else if(sse_j == SSE_Type::SHEET_TYPE)
          return this->m_rho;
        else
          return this->m_rho / 2;
      else
        return this->m_rho;
    };

    //OLD VERSION USED STRUCTURE KEPT HERE UNTIL TESTING
    // template <class StructureType>
    // double
    // T_Kpax<StructureType>::
    // get_gap_penalty(const Canonized_residue& CA_i, const Canonized_residue& CA_i_minus_one)
    // {
    //   //gap penalty policy explained in dave ritchie's paper
    //   if(CA_i.get_SSE_type() == CA_i_minus_one.get_SSE_type())
    //     if(CA_i.get_SSE_type() == SSE_Type::HELIX_TYPE)
    //       return 2 * this->m_rho;
    //     else if(CA_i.get_SSE_type() == SSE_Type::SHEET_TYPE)
    //       return this->m_rho;
    //     else
    //       return this->m_rho / 2;
    //   else
    //     return this->m_rho;
    // };

    template <class StructureType>
    void
    T_Kpax<StructureType>::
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
          double helix_score = this->compute_local_score(*it, template_helix);
          double strand_score = this->compute_local_score(*it, template_strand);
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
    T_Kpax<StructureType>::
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
          double helix_score = this->compute_local_score(*it, template_helix);
          double strand_score = this->compute_local_score(*it, template_strand);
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
    T_Kpax<StructureType>::
    write_local_distance_matrix(const Structure_type& struct_1, const Structure_type& struct_2)
    {
      std::ofstream out("local_score.csv");
      for(unsigned i = 0; i < struct_1.size(); i++)
        out << "," << i;
      out << std::endl;
      for(unsigned i = 0; i < struct_1.size(); i++)
        {
          std::stringstream ss;
          ss << i;
          for(unsigned j = 0; j < struct_2.size(); j++)
            {
              const Canonized_residue& CA_i = struct_1[i];
              const Canonized_residue& CA_j = struct_2[j];
              double K_ij_local = this->compute_local_score(CA_i, CA_j);
              ss << "," << std::setprecision(2) << K_ij_local;
            }
          out << ss.str() << std::endl;
        }
      out.close();
    }

    template <class StructureType>
    void
    T_Kpax<StructureType>::
    write_spatial_distance_matrix(const Structure_type& struct_1, const Structure_type& struct_2)
    {
      std::ofstream out("spatial_score.csv");
      for(unsigned i = 0; i < struct_1.size(); i++)
        out << "," << i;
      out << std::endl;
      for(unsigned i = 0; i < struct_1.size(); i++)
        {
          std::stringstream ss;
          ss << i;
          for(unsigned j = 0; j < struct_2.size(); j++)
            {
              const Canonized_residue& CA_i = struct_1[i];
              const Canonized_residue& CA_j = struct_2[j];
              double K_ij_spatial = this->compute_spatial_score(CA_i, CA_j);
              ss << "," << std::setprecision(2) << K_ij_spatial;
            }
          out << ss.str() << std::endl;
        }
      out.close();
    }

    template <class StructureType>
    void
    T_Kpax<StructureType>::
    perform_K_score_DP_step(const Structure_type& struct_1, const Structure_type& struct_2)
    {
      unsigned memory_size = std::max(struct_1.size(), struct_2.size());
      //Index 0 represents the case where no residue is taken from the corresponding chain
      //So in the following we substract one to each index to access residues in the structures
      std::vector<Aligned_pair> template_vector;
      template_vector.reserve(memory_size);
      this->m_D.assign((struct_1.size() + 1) * (struct_2.size() + 1), std::make_pair(0, template_vector));

      for(unsigned i = 1; i < struct_1.size() + 1; i++)
        {
          for(unsigned j = 1; j < struct_2.size() + 1; j++)
            {
              //gap extension for residue i of chain A
              double P_A_i = 0;
              //gap extension for residue j of chain B
              double P_B_j = 0;

              if(!(struct_1[i-1].is_break_border()))
                {
                  if(i == 1)
                    P_A_i = this->m_rho;
                  else
                    P_A_i = this->get_gap_penalty_i(i-1);
                }

              if(!(struct_2[j-1].is_break_border()))
                {
                  if(j == 1)
                    P_B_j = this->m_rho;
                  else
                    P_B_j = this->get_gap_penalty_j(j-1);
                }

              double K_ij = this->compute_Kpax_score(struct_1[i-1], struct_2[j-1]);

              //In the scenario where i and j are matched, the score will be D[i-1, j-1] + Kij
              // Note that we linearize the matrix so that D[i, j] = D[i * (chain B size) + j]
              double ij_match = this->m_D[(struct_2.size() + 1) * (i - 1) + j - 1].first + K_ij;

              //We add a gap instead of the i-th residue of chain A. The score is then: D[i, j-1] - PAi
              double i_gap = this->m_D[(struct_2.size() + 1) * i + j - 1].first - P_A_i;

              //We add a gap instead of the j-th residue of chain B. The score is then: D[i-1, j] - PBj
              double j_gap = this->m_D[(struct_2.size() + 1) * (i - 1) + j].first - P_B_j;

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
              else if ((i_gap >= ij_match) and (i_gap >= j_gap))
                {
                  //update the score
                  this->m_D[(struct_2.size() + 1) * i + j].first = i_gap;
                  //get the alignment as it stands
                  this->m_D[(struct_2.size() + 1) * i + j].second = this->m_D[(struct_2.size() + 1) * i + (j - 1)].second;
                  //update the alignment (with the gap)
                  //(this->m_D[(struct_2.size() + 1) * i + j].second).push_back(std::make_pair(-1, j-1));
                }
              //third scenario, adding a gap on chain B is the best solution
              else
                {
                  //update the score
                  this->m_D[(struct_2.size() + 1) * i + j].first = j_gap;
                  //get the alignment as it stands
                  this->m_D[(struct_2.size() + 1) * i + j].second = this->m_D[(struct_2.size() + 1) * (i - 1) + j].second;
                  //update the alignment (with the gap)
                  //(this->m_D[(struct_2.size() + 1) * i + j].second).push_back(std::make_pair(i-1, -1));
                }
            }
        }
    }

    template <class StructureType>
    void
    T_Kpax<StructureType>::
    perform_initial_3D_superposition()
    {
      
    };

    template <class StructureType>
    void
    T_Kpax<StructureType>::
    perform_G_score_DP_step()
    {
      
    };

    template <class StructureType>
    void
    T_Kpax<StructureType>::
    work(const Structure_type& struct_1, const Structure_type& struct_2)
    {
      //first do the DP and find possible pairings using the K score (see paper for details)
      this->perform_K_score_DP_step(struct_1, struct_2);

      //Then compute initial 3D superposition (see paper for details)
      this->perform_initial_3D_superposition();

      //Then do further rounds of DP with G score (see paper for details)
      this->perform_G_score_DP_step();
    };

    template <class StructureType>
    template <class OutputIterator>
    typename T_Kpax<StructureType>::
    Score_type
    T_Kpax<StructureType>::
    operator()(const StructureType& struct_1, const StructureType& struct_2, OutputIterator out)
    {

      this->initialize_in_built_structures_1(struct_1);
      this->initialize_in_built_structures_2(struct_2);

      //do the dynamic programing
      this->work(struct_1, struct_2);

      unsigned optimal_index = this->m_D.size() - 1;
      Alignment_type alignment = this->m_D[optimal_index].second;
      Score_type score = this->m_D[optimal_index].first;

      //put in output iterator
      for(typename Alignment_type::iterator it = alignment.begin();
          it != alignment.end();
          it++)
        *out = std::make_pair(it->first, it->second);

      //return the score
      return score; 
    };

  }//end namespace CSB

}//end namespace SBL

#endif
