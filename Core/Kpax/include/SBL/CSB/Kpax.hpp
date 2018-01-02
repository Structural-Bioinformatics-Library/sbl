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

      typedef StructureType                          Structure_type;

      typedef T_Kpax<Structure_type>                 Self;

      typedef typename Structure_type::value_type    Canonized_residue;

      typedef typename Canonized_residue::SSE_Type   SSE_Type;

      typedef std::pair<int, int>                    Aligned_pair;

      typedef std::vector<Aligned_pair>              Alignment_type;

      typedef double                                 Score_type;

      typedef std::pair<Score_type, Alignment_type>  DP_matrix_item;

      typedef std::vector<DP_matrix_item>            DP_matrix;

      typedef std::map<int, double>                  Parameter_map;

      typedef std::vector<SSE_Type>                  SSE_map;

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

      inline double get_gap_penalty(const Canonized_residue& CA_i, const Canonized_residue& CA_i_minus_one);

      inline double get_multiplicity(const Canonized_residue& CA_i, const Canonized_residue& CA_j);

      inline void write_local_distance_matrix(const Structure_type& struct_1, const Structure_type& struct_2);

      inline void write_spatial_distance_matrix(const Structure_type& struct_1, const Structure_type& struct_2);

      //! @}

    }; //end class T_Kpax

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

          double squared_distance = compute_squared_distance(CA_i[k], CA_j[k]);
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

          double squared_distance = compute_squared_distance(CA_i.get_virtual_atom(k), CA_j.get_virtual_atom(k));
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
    get_gap_penalty(const Canonized_residue& CA_i, const Canonized_residue& CA_i_minus_one)
    {
      //return this->m_rho;
      //gap penalty policy explained in dave ritchie's paper
      if(CA_i.get_SSE_type() == CA_i_minus_one.get_SSE_type())
        if(CA_i.get_SSE_type() == SSE_Type::HELIX_TYPE)
          return 2 * this->m_rho;
        else if(CA_i.get_SSE_type() == SSE_Type::SHEET_TYPE)
          return this->m_rho;
        else
          return this->m_rho / 2;
      else
        return this->m_rho;
    };

    template <class StructureType>
    void
    T_Kpax<StructureType>::
    write_local_distance_matrix(const Structure_type& struct_1, const Structure_type& struct_2)
    {
      std::cout << "Local score" << std::endl << std::endl;
      std::cout << " ";
      for(unsigned i = 0; i < struct_1.size(); i++)
        std::cout << "\t" << i;
      std::cout << std::endl << std::endl;
      for(unsigned i = 0; i < struct_1.size(); i++)
        {
          std::stringstream ss;
          ss << i;
          for(unsigned j = 0; j < struct_2.size(); j++)
            {
              const Canonized_residue& CA_i = struct_1[i];
              const Canonized_residue& CA_j = struct_2[j];
              double K_ij_local = this->compute_local_score(CA_i, CA_j);
              ss << "\t" << std::setprecision(2) << K_ij_local;
            }
          std::cout << ss.str() << std::endl << std::endl;
        }
    }

    template <class StructureType>
    void
    T_Kpax<StructureType>::
    write_spatial_distance_matrix(const Structure_type& struct_1, const Structure_type& struct_2)
    {
      std::cout << "Spatial score" << std::endl << std::endl;
      std::cout << " ";
      for(unsigned i = 0; i < struct_1.size(); i++)
        std::cout << "\t" << i;
      std::cout << std::endl << std::endl;
      for(unsigned i = 0; i < struct_1.size(); i++)
        {
          std::stringstream ss;
          ss << i;
          for(unsigned j = 0; j < struct_2.size(); j++)
            {
              const Canonized_residue& CA_i = struct_1[i];
              const Canonized_residue& CA_j = struct_2[j];
              double K_ij_spatial = this->compute_spatial_score(CA_i, CA_j);
              ss << "\t" << std::setprecision(2) << K_ij_spatial;
            }
          std::cout << ss.str() << std::endl << std::endl;
        }
    }
    
    template <class StructureType>
    void
    T_Kpax<StructureType>::
    work(const Structure_type& struct_1, const Structure_type& struct_2)
    {
      // this->write_local_distance_matrix(struct_1, struct_2);
      // this->write_spatial_distance_matrix(struct_1, struct_2);
      // std::exit(0);
      unsigned memory_size = std::max(struct_1.size(), struct_2.size());
      //Index 0 represents the case where no residue is taken from the corresponding chain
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
                    P_A_i = this->get_gap_penalty(struct_1[i-1], struct_1[i-2]);
                }

              if(!(struct_2[j-1].is_break_border()))
                {
                  if(j == 1)
                    P_B_j = this->m_rho;
                  else
                    P_B_j = this->get_gap_penalty(struct_2[j-1], struct_2[j-2]);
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

    };

    template <class StructureType>
    template <class OutputIterator>
    typename T_Kpax<StructureType>::
    Score_type
    T_Kpax<StructureType>::
    operator()(const StructureType& struct_1, const StructureType& struct_2, OutputIterator out)
    {
      //do the dynamic programing
      this->work(struct_1, struct_2);

      unsigned optimal_index = this->m_D.size() - 1;
      Alignment_type alignment = this->m_D[optimal_index].second;
      Score_type score = this->m_D[optimal_index].first;

      for(int i = 0; i < struct_1.size() + 1; i++)
        for(int j = 0; j < struct_2.size() + 1; j++)
          std::cout << i << " " << j << " " << this->m_D[(struct_2.size() + 1) * i + j].first << std::endl;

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
