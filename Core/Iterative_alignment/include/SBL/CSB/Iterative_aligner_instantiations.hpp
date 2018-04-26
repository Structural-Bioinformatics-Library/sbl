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
#ifndef _SBL_CSB_ITERATIVE_ALIGNER_INSTANTIATIONS_HPP_
#define _SBL_CSB_ITERATIVE_ALIGNER_INSTANTIATIONS_HPP_

/** \file Iterative_aligner_instantiations.hpp
    \brief Given two structures, align them using iterative aligners with various
    seeding strategies such as: the Kpax algorithm from D. Ritchie (add ref), the Apurva algorithm (add ref).
    Also provides an identity iterative alignment which queries an identity alignment for the best local fit.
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

#ifndef _SBL_CSB_ITERATIVE_ALIGNER_HPP_
#include <SBL/CSB/Iterative_aligner.hpp>
#endif

#ifndef _SBL_CSB_ITERATIVE_ALIGNER_IDENTITY_HPP_
#include <SBL/CSB/Iterative_aligner_identity.hpp>
#endif

#ifndef _SBL_CSB_SEEDER_DP_SCORE_HPP_
#include <SBL/CSB/Seeder_DP_score.hpp>
#endif

#ifndef _SBL_CSB_SCORE_COMPUTER_K_HPP_
#include <SBL/CSB/Score_computer_K.hpp>
#endif

#ifndef _SBL_CSB_SCORE_COMPUTER_NNN_HPP_
#include <SBL/CSB/Score_computer_NNN.hpp>
#endif

#ifndef _SBL_CSB_SEEDER_BASIC_HPP_
#include <SBL/CSB/Seeder_basic.hpp>
#endif

namespace SBL
{
  namespace CSB
  {

    template <class StructureType>
    class T_Kpax;

    template <class StructureType>
    class T_Identity_alignment_iterative;

    struct G_Score_computer
    {

      static double s_sigma_pose;

      template <class ParticleCoordinates>
      double operator()(const ParticleCoordinates& pc1, const ParticleCoordinates& pc2)
      {
        double squared_distance = CGAL::squared_distance(pc1, pc2);
        if(CGAL::sqrt(squared_distance) >= 12)
          return 0;
        double exponent = squared_distance / (4 * this->s_sigma_pose * this->s_sigma_pose);
        return std::exp(-exponent);
      }
    };

    double G_Score_computer::s_sigma_pose = 1.4;

    //Seeder_DP_score instantiated with the K score computer is the Kpax seeder
    //Instantiation of the iterative aligner with the Kpax seeder and G score computer yields the
    //Kpax algorithm
    template <class StructureType>
    class T_Kpax : public T_Iterative_aligner<StructureType,
                                              T_Seeder_DP_score<StructureType, T_Score_computer_K<typename StructureType::value_type> >,
                                              G_Score_computer>
    {
    public:

      typedef StructureType                                                                        Structure_type;

      typedef T_Kpax<Structure_type>                                                               Self;

      typedef typename Structure_type::value_type                                                  Canonized_residue;

      typedef T_Score_computer_K<Canonized_residue>                                                Score_computer_K;

      typedef T_Seeder_DP_score<Structure_type, Score_computer_K>                                  Seeder_kpax;

      typedef T_Iterative_aligner<Structure_type, Seeder_kpax, G_Score_computer> Base;

    public:

      inline T_Kpax() : Base() {};

    };

    //Seeder_DP_score instantiated with the NNN score computer is the NNN seeder
    //Instantiation of the iterative aligner with the NNN seeder and G score computer yields the
    //NNNIA algorithm
    template <class StructureType>
    class T_NINA : public T_Iterative_aligner<StructureType,
                                              T_Seeder_DP_score<StructureType, T_Score_computer_NNN<typename StructureType::value_type> >,
                                              G_Score_computer>
    {
    public:

      typedef StructureType                                                                        Structure_type;

      typedef T_NINA<Structure_type>                                                               Self;

      typedef typename Structure_type::value_type                                                  Canonized_residue;

      typedef T_Score_computer_NNN<Canonized_residue>                                              Score_computer_NNN;

      typedef T_Seeder_DP_score<Structure_type, Score_computer_NNN>                                Seeder_NNN;

      typedef T_Iterative_aligner<Structure_type, Seeder_NNN, G_Score_computer> Base;

    public:

      inline T_NINA() : Base() {};

    };

    //Identity iterative alignment
    template <class StructureType>
    class T_Identity_alignment_iterative : public T_Iterative_aligner_identity<StructureType, T_Seeder_basic<StructureType>, G_Score_computer>
    {
    public:

      typedef StructureType                                                                          Structure_type;

      typedef T_Identity_alignment_iterative<Structure_type>                                         Self;

      typedef T_Seeder_basic<Structure_type>                                                         Seeder;
      typedef T_Iterative_aligner_identity<Structure_type,
                                           Seeder,
                                           G_Score_computer>                                         Base;

    public:

      inline T_Identity_alignment_iterative() : Base() {};

    };

  }//end namespace CSB
}//end namespace SBL

#endif
