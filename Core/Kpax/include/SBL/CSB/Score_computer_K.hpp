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
#ifndef _SBL_CSB_SCORE_COMPUTER_K_HPP_
#define _SBL_CSB_SCORE_COMPUTER_K_HPP_

#ifndef _CGAL_CARTESIAN_D_H_
#define _CGAL_CARTESIAN_D_H_
#include <CGAL/Cartesian_d.h>
#endif

/** \file Score_computer_K.hpp
    \brief Given two canonized segments, compute the K score.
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

    template <class CanonizedResidue>
    class T_Score_computer_K;


    /**
       \sbl_add_package_main_class{Iterative_alignment, T_Score_computer_K,

       \details Given two canonized residues, compute the so-called K score for the Kpax algorithm (D. Ritchie)
       }
    */

    template <class CanonizedResidue>
    class T_Score_computer_K
    {

    public:

      typedef CanonizedResidue                              Canonized_residue;

      typedef T_Score_computer_K<Canonized_residue>         Self;

      typedef typename Canonized_residue::Canonized_segment Canonized_segment;

      typedef double                                        Score_type;

      typedef std::map<int, double>                         Parameter_map;

      typedef typename CGAL::Cartesian<double>::Point_3     Point_3;
    private:

      //! Should we use the spatial score (D. Ritchie suggests turning it off for structures
      // larger than 180 residues)
      bool m_spatial_on;

      //! Contains the sigma parameters with respect to the cannonized Calpha path index
      static Parameter_map s_sigmas;

      //! Contains the tau parameters with respect to the cannonized Calpha path index
      static Parameter_map s_taus;

      //! Contains the beta parameters with respect to the cannonized Calpha path index
      static Parameter_map s_betas;

      //! Ponderation for the local score
      static double s_w_l;

      //! Ponderation for the spatial score
      static double s_w_s;

      //! Ponderation for the blosum score
      static double s_w_b;

      //! Sliding window size
      static int s_n;

      // introduce a bias when there is sequence identity
      static double s_k_bias;

      //to test wether a given canonized residue is a strand
      static Canonized_segment s_strand;

      //to test wether a given canonized residue is a helix
      static Canonized_segment s_helix;

      //! @}
      //! \name Constructors
      //! @{

    public:

      //! Default constructor
      inline T_Score_computer_K();

      //! Specify whether to use the spatial score
      inline T_Score_computer_K(bool spatial_on);

      //! Copy constructor
      inline T_Score_computer_K(const Self& other);

      //! @}
      //! \name Internal public methods
      //! @{

    public:

      inline Score_type operator()(const Canonized_residue& CA_i, const Canonized_residue& CA_j);

      static inline void add_options(boost::program_options::options_description& options);

      inline Score_type get_template_strand_score(const Canonized_residue& res);

      inline Score_type get_template_helix_score(const Canonized_residue& res);

      template <class StructureType>
      inline void write_local_distance_matrix(const std::string& prefix, const StructureType& struct_1, const StructureType& struct_2);

      template <class StructureType>
      inline void write_spatial_distance_matrix(const std::string& prefix, const StructureType& struct_1, const StructureType& struct_2);

      //! @}
      //! \name Internal private methods
      //! @{

    private:

      inline double compute_local_score(const Canonized_residue& CA_i, const Canonized_residue& CA_j, int n = s_n);

      inline double compute_spatial_score(const Canonized_residue& CA_i, const Canonized_residue& CA_j, int n = s_n);

      inline double compute_blosum_score(const Canonized_residue& CA_i, const Canonized_residue& CA_j);

      inline double compute_K_score(const Canonized_residue& CA_i, const Canonized_residue& CA_j, bool spatial);

      inline double get_multiplicity(const Canonized_residue& CA_i, const Canonized_residue& CA_j);

      //! @}

    }; //end class T_Score_computer_K

    template <class CanonizedResidue>
    int
    T_Score_computer_K<CanonizedResidue>::
    s_n = 3;

    //local ponderation
    template <class CanonizedResidue>
    double
    T_Score_computer_K<CanonizedResidue>::
    s_w_l = 0.5;

    //spatial ponderation
    template <class CanonizedResidue>
    double
    T_Score_computer_K<CanonizedResidue>::
    s_w_s = 0.5;

    //blossum ponderation
    template <class CanonizedResidue>
    double
    T_Score_computer_K<CanonizedResidue>::
    s_w_b = 0;

    template <class CanonizedResidue>
    typename T_Score_computer_K<CanonizedResidue>::Parameter_map
    T_Score_computer_K<CanonizedResidue>::
    s_sigmas = {
      {-3 , 5.414},
      {-2 , 3.557},
      {-1 , 1.023},
      {0 , 0},
      {1 , 1.431},
      {2 , 3.68},
      {3 , 5.487}
    };

    //default taus
    template <class CanonizedResidue>
    typename T_Score_computer_K<CanonizedResidue>::Parameter_map
    T_Score_computer_K<CanonizedResidue>::
    s_taus = {
      {-3 , 5.595},
      {-2 , 3.953},
      {-1 , 2.174},
      {0 , 0},
      {1 , 2.416},
      {2 , 4.101},
      {3 , 5.713}
    };

    //default betas
    template <class CanonizedResidue>
    typename T_Score_computer_K<CanonizedResidue>::Parameter_map
    T_Score_computer_K<CanonizedResidue>::
    s_betas = {
      {-3 , 1},
      {-2 , 1},
      {-1 , 1},
      {0 , 1},
      {1 , 1},
      {2 , 1},
      {3 , 1}

    };

    template <class CanonizedResidue>
    typename T_Score_computer_K<CanonizedResidue>::Canonized_segment
    T_Score_computer_K<CanonizedResidue>::
    s_strand = {
      {-2, Point_3(4.12383, 0.230488, 5.38752)},
      {-1, Point_3(3.28553, -0.664512, 1.79051)},
      {1, Point_3(-0.922124, -1.10046, -3.51854)},
      {2, Point_3(-4.11275, -0.237963, -5.39573)}
    };

    template <class CanonizedResidue>
    typename T_Score_computer_K<CanonizedResidue>::Canonized_segment
    T_Score_computer_K<CanonizedResidue>::
    s_helix = {
      {-2, Point_3(4.66262, 2.68212, -0.480047)},
      {-1, Point_3(3.63558, -0.734227, 0.830437)},
      {1, Point_3(0.978633, 1.04936, -3.51908)},
      {2, Point_3(2.96297, -2.16038, -3.96341)}
    };

    //Implementation
    template <class CanonizedResidue>
    T_Score_computer_K<CanonizedResidue>::
    T_Score_computer_K()
      : m_spatial_on(true)
    {
    };

    template <class CanonizedResidue>
    T_Score_computer_K<CanonizedResidue>::
    T_Score_computer_K(bool spatial_on)
      : m_spatial_on(spatial_on)
    {
    };

    template <class CanonizedResidue>
    T_Score_computer_K<CanonizedResidue>::
    T_Score_computer_K(const Self& other)
      : m_spatial_on(other.m_spatial_on)
    {
    };

    template <class CanonizedResidue>
    void
    T_Score_computer_K<CanonizedResidue>::
    add_options(boost::program_options::options_description& options)
    {
      options.add_options()
        ("kpax-local-weight", boost::program_options::value<double>(&s_w_l)->default_value(0.5), "Local score ponderation")
        ("kpax-spatial-weight", boost::program_options::value<double>(&s_w_s)->default_value(0.5), "Spatial score ponderation")
        ("kpax-blossum-weight", boost::program_options::value<double>(&s_w_b)->default_value(0.0), "Blossum score ponderation")
        ("kpax-k-bias", boost::program_options::value<double>(&s_k_bias)->default_value(1.0), "K score multiplicity bias when there is sequence identity");
    }

    template <class CanonizedResidue>
    typename T_Score_computer_K<CanonizedResidue>::Score_type
    T_Score_computer_K<CanonizedResidue>::
    get_template_strand_score(const Canonized_residue& res)
    {
      //set up the template strand
      Canonized_residue template_strand;
      template_strand.set_segment(Self::s_strand);
      return this->compute_local_score(res, template_strand, 2);
    };

    template <class CanonizedResidue>
    typename T_Score_computer_K<CanonizedResidue>::Score_type
    T_Score_computer_K<CanonizedResidue>::
    get_template_helix_score(const Canonized_residue& res)
    {
      //set up the template helix
      Canonized_residue template_helix;
      template_helix.set_segment(Self::s_helix);
      return this->compute_local_score(res, template_helix, 2);
    };

    template <class CanonizedResidue>
    double
    T_Score_computer_K<CanonizedResidue>::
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

    template <class CanonizedResidue>
    typename T_Score_computer_K<CanonizedResidue>::Score_type
    T_Score_computer_K<CanonizedResidue>::
    compute_local_score(const Canonized_residue& CA_i, const Canonized_residue& CA_j, int n)
    {
      double exponent = 0;
      double multiplicity = this->get_multiplicity(CA_i, CA_j);
      if(multiplicity < 0)
        return 0;
      for(int k = -n; k <= n; k++)
        {
          if (k == 0) continue;

          //To handle borders:
          if (!CA_i.is_in_segment(k) | !CA_j.is_in_segment(k))
            continue;

          double squared_distance = CGAL::squared_distance(CA_i[k], CA_j[k]);
          //double squared_distance = compute_squared_distance(CA_i[k], CA_j[k]);

          double segment_score = (this->s_betas[k] * squared_distance) / (4 * this->s_sigmas[k] * this->s_sigmas[k]);
          exponent += multiplicity * (this->s_betas[k] * squared_distance) / (4 * this->s_sigmas[k] * this->s_sigmas[k]);
        }
      return std::exp(-exponent);
    };


    template <class CanonizedResidue>
    typename T_Score_computer_K<CanonizedResidue>::Score_type
    T_Score_computer_K<CanonizedResidue>::
    compute_spatial_score(const Canonized_residue& CA_i, const Canonized_residue& CA_j, int n)
    {
      double exponent = 0;
      double multiplicity = this->get_multiplicity(CA_i, CA_j);
      if(multiplicity < 0)
        return 0;
      for(int k = -n; k <= n; k++)
        {
          if(k == 0) continue;

          //To handle borders:
          if (!CA_i.is_in_segment(k) | !CA_j.is_in_segment(k))
            continue;

          double squared_distance = CGAL::squared_distance(CA_i.get_virtual_atom(k), CA_j.get_virtual_atom(k));
          //double squared_distance = compute_squared_distance(CA_i.get_virtual_atom(k), CA_j.get_virtual_atom(k));
          exponent += multiplicity * (this->s_betas[k] * squared_distance) / (4 * this->s_taus[k] * this->s_taus[k]); 
        }
      return std::exp(-exponent);
    };

    template <class CanonizedResidue>
    double
    T_Score_computer_K<CanonizedResidue>::
    compute_blosum_score(const Canonized_residue& CA_i, const Canonized_residue& CA_j)
    {
      //XRT:: TO BE IMPLEMENTED (IN HIS PAPER DAVE RITCHIE USES W_B = 0 AS DEFAULT)
      return 0;
    };

    template <class CanonizedResidue>
    typename T_Score_computer_K<CanonizedResidue>::Score_type
    T_Score_computer_K<CanonizedResidue>::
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

    template <class CanonizedResidue>
    typename T_Score_computer_K<CanonizedResidue>::Score_type
    T_Score_computer_K<CanonizedResidue>::
    operator()(const Canonized_residue& CA_i, const Canonized_residue& CA_j)
    {
      return this->compute_K_score(CA_i, CA_j, m_spatial_on);
    };

    template <class CanonizedResidue>
    template <class StructureType>
    void
    T_Score_computer_K<CanonizedResidue>::
    write_local_distance_matrix(const std::string& prefix, const StructureType& struct_1, const StructureType& struct_2)
    {
      std::ofstream out(prefix + "local_score.csv");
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

    template <class CanonizedResidue>
    template <class StructureType>
    void
    T_Score_computer_K<CanonizedResidue>::
    write_spatial_distance_matrix(const std::string& prefix, const StructureType& struct_1, const StructureType& struct_2)
    {
      std::ofstream out(prefix + "spatial_score.csv");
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

  }//end namespace CSB

}//end namespace SBL

#endif
