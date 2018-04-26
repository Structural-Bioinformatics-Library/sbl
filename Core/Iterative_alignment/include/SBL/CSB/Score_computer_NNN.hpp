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
#ifndef _SBL_CSB_SCORE_COMPUTER_NNN_HPP_
#define _SBL_CSB_SCORE_COMPUTER_NNN_HPP_

#ifndef _CGAL_CARTESIAN_D_H_
#define _CGAL_CARTESIAN_D_H_
#include <CGAL/Cartesian_d.h>
#endif

/** \file Score_computer_NNN.hpp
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
    class T_Score_computer_NNN;


    /**
       \sbl_add_package_main_class{Iterative_alignment, T_Score_computer_NNN,

       \details Given two canonized residues, compute the so-called K score for the Kpax algorithm (D. Ritchie)
       }
    */

    template <class CanonizedResidue>
    class T_Score_computer_NNN
    {

    public:

      typedef CanonizedResidue                              Canonized_residue;

      typedef T_Score_computer_NNN<Canonized_residue>       Self;

      typedef typename Canonized_residue::K                 K;

      typedef typename K::FT                                Score_type;

      typedef std::map<int, double>                         Parameter_map;

      typedef typename Canonized_residue::Point_3           Point_3;

      struct NNN_function
      {
        //function associated to residues i and j
        const Canonized_residue& m_CA_i;
        const Canonized_residue& m_CA_j;

        //number of nearest neighbors
        unsigned m_n;

        //sigma paramter
        double m_sigma;

        NNN_function(const Canonized_residue& CA_i, const Canonized_residue CA_j, unsigned n, double sigma)
          : m_CA_i(CA_i),
            m_CA_j(CA_j),
            m_n(n),
            m_sigma(sigma)
        {
        };

        Score_type operator()(double x)
        {
          const double pi = 3.1415926535897;

          //get signature function value for each residue
          double CA_i_fx = 0;
          double CA_j_fx = 0;
          for(std::size_t n = 0; n < this->m_n; n++)
            {
              CA_i_fx += std::exp(-0.5 * ((x - m_CA_i.get_nn_distance(n)) / this->m_sigma) * ((x - m_CA_i.get_nn_distance(n)) / this->m_sigma));
              CA_j_fx += std::exp(-0.5 * ((x - m_CA_j.get_nn_distance(n)) / this->m_sigma) * ((x - m_CA_j.get_nn_distance(n)) / this->m_sigma));
            }
          CA_i_fx *= (1/(this->m_sigma * CGAL::sqrt(2*pi)));
          CA_j_fx *= (1/(this->m_sigma * CGAL::sqrt(2*pi)));

          //|f_i(x) - f_j(x)|
          return std::abs(CA_i_fx - CA_j_fx);
        }
      };

    private:

      static unsigned s_n;

      static double s_sigma;

      double m_number_rect;

      //! @}
      //! \name Constructors
      //! @{

    public:

      //! Default constructor
      inline T_Score_computer_NNN();

      //! Specify whether to use the spatial score
      inline T_Score_computer_NNN(bool dummy);

      //! Copy constructor
      inline T_Score_computer_NNN(const Self& other);

      //! @}
      //! \name Internal public methods
      //! @{

    public:

      inline Score_type operator()(const Canonized_residue& CA_i, const Canonized_residue& CA_j);

      static inline void add_options(boost::program_options::options_description& options);

      //! @}
      //! \name Internal private methods
      //! @{

    private:

      //! @}

    }; //end class T_Score_computer_NNN

    template <class CanonizedResidue>
    unsigned
    T_Score_computer_NNN<CanonizedResidue>::
    s_n = 50;

    template <class CanonizedResidue>
    double
    T_Score_computer_NNN<CanonizedResidue>::
    s_sigma = 1.4;

    //Implementation
    template <class CanonizedResidue>
    T_Score_computer_NNN<CanonizedResidue>::
    T_Score_computer_NNN()
      : m_number_rect(100)
    {
    };

    template <class CanonizedResidue>
    T_Score_computer_NNN<CanonizedResidue>::
    T_Score_computer_NNN(bool dummy)
      : m_number_rect(100)
    {
    };

    template <class CanonizedResidue>
    T_Score_computer_NNN<CanonizedResidue>::
    T_Score_computer_NNN(const Self& other)
      : m_number_rect(other.m_rect)
    {
    };

    template <class CanonizedResidue>
    void
    T_Score_computer_NNN<CanonizedResidue>::
    add_options(boost::program_options::options_description& options)
    {
      options.add_options()
        ("nina-num-nn", boost::program_options::value<unsigned>(&s_n)->default_value(50), "Number of nearest neighbors")
        ("nina-sigma", boost::program_options::value<double>(&s_sigma)->default_value(1.4), "Sigma parameter for NINA gaussian");
    }

    template <class CanonizedResidue>
    typename T_Score_computer_NNN<CanonizedResidue>::Score_type
    T_Score_computer_NNN<CanonizedResidue>::
    operator()(const Canonized_residue& CA_i, const Canonized_residue& CA_j)
    {
      //we cannot integrate to infinity (duh...) so we look for acceptable bounds
      double min_dist = std::min(CA_i.get_nn_distance(0), CA_j.get_nn_distance(0));
      double max_dist = std::max(CA_i.get_nn_distance(29), CA_j.get_nn_distance(29));
      min_dist -= 5 * this->s_sigma;
      max_dist += 5 * this->s_sigma;

      //step for the approximate integration
      double step = (max_dist - min_dist) / this->m_number_rect;

      //compute the approximate integral
      NNN_function f(CA_i, CA_j, this->s_n, this->s_sigma);
      Score_type integral = 0;
      for(std::size_t i = 0; i < this->m_number_rect; i++)
        integral += f(min_dist + (i * 0.5) * step) * step;

      integral /= (max_dist - min_dist);
      return 1 - integral;
    }

  }//end namespace CSB

}//end namespace SBL

#endif
