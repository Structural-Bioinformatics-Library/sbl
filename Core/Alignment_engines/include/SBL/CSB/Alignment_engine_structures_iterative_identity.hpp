// Copyright (c) 2008-2016 Inria Sophia Antipolis - Méditerranée (France).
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
//

#ifndef _SBL_CSB_ALIGNMENT_ENGINE_STRUCTURES_ITERATIVE_IDENTITY_HPP_
#define _SBL_CSB_ALIGNMENT_ENGINE_STRUCTURES_ITERATIVE_IDENTITY_HPP_

/**
   \file Alignment_engine_structures_iterative_identity.hpp
   \brief Base engine for making iterative queries in the identity alignment to find a best local fit.
   \author Frederic Cazals and Tom Dreyfus and Romain Tetley
   \details
   <b>Namespace</b>: CSB\n

   <b>Dependency level</b>: 0\n
 
   <b>Dependency list</b> : None\n
 
   <b>External Dependency list</b> : None
*/

#ifndef _SBL_CSB_ALIGNMENT_ENGINE_STRUCTURES_HPP_
#include <SBL/CSB/Alignment_engine_structures.hpp>
#endif


#ifndef _SBL_CSB_ITERATIVE_ALIGNER_INSTANTIATIONS_HPP_
#include <SBL/CSB/Iterative_aligner_instantiations.hpp>
#endif

namespace SBL
{

  namespace CSB
  {

    //List of classes
    template <class StructureType, class FT, class MolecularDistance>
    class T_Alignment_engine_structures_iterative_identity;

    /**
       \sbl_add_package_main_class{Alignment_engines,T_Alignment_engine_structures_iterative_identity,
       Base engine for making queries in a identity alignment setting for a best local fit,

       \details 
       
       It inherits from the generic interface for all alignments and
       provide its base functionality. It also implements
       functionality specific to structural alignments\, in particular
       for anaylzing and comparing alignments. The specific functionality concerns:

       <ul>
       <li> the molecular distance between the two aligned structures (e.g the lRMSD)\,</li>
       <li> the Distance Difference Matrix (DDM)\,</li>
       <li> the dRMSD of the alignment.</li>
       </ul>

       Due to geometric nature of the structural alignment\, the
       structure type requires that its units define 3D
       coordinates\, i.e the Alignment_unit defines methods x()\, y()
       and z().

       \tparam StructureType Representation of a structure : it requires in particular to define the type Alignment_unit for the geometric representation of a unit to align (e.g a residue or a nucleotid with associated 3D coordinates)\, the type Alignment_unit_rep for indexing the units in the structure\, the method size() to return the length of the sequence\, and the operator [Alignment_unit_rep] for accessing to the corresponding unit of the structure. Additionally\, each element should be / provide access to a Cannonized Calpha path (as defined in add ref). 

       \tparam FT Number type representation used for all statistics except the algorithm score.

       \tparam MolecularDistance Distance functor between two molecular structures (default is lRMSD).
       }
    */
    template <class StructureType,
	      class FT = double,
	      class MolecularDistance = T_Least_RMSD_cartesian<typename CGAL::Cartesian_d<FT>::Point_d> >
    class T_Alignment_engine_structures_iterative_identity : public T_Alignment_engine_structures<StructureType, typename SBL::CSB::T_Identity_alignment_iterative<StructureType>, FT>
    {

      //Types

    public:

      typedef T_Alignment_engine_structures_iterative_identity<StructureType, FT, MolecularDistance>   Self;

      typedef typename SBL::CSB::T_Identity_alignment_iterative<StructureType>                       Aligner_algorithm;

      typedef T_Alignment_engine_structures<StructureType, Aligner_algorithm, FT>                    Base;

      //! \copydoc T_Alignment_engine::Alignment_unit
      typedef typename Base::Alignment_unit                                                          Alignment_unit;

      //! \copydoc T_Alignment_engine::Alignment_unit_rep
      typedef typename Base::Alignment_unit_rep                                                      Alignment_unit_rep;

      //! \copydoc T_Alignment_engine::Alignment_unit_name
      typedef typename Base::Alignment_unit_name                                                     Alignment_unit_name;

      //! \copydoc T_Alignment_engine::Score_type
      typedef typename Base::Score_type                                                              Score_type;

      //! \copydoc T_Alignment_engine::Aligned_pair
     typedef typename Base::Aligned_pair                                                             Aligned_pair;

      //! \copydoc T_Alignment_engine::Alignment_type
     typedef typename Base::Alignment_type                                                           Alignment_type;
      
      //! \copydoc T_Alignment_engine::Substitution_matrix
      typedef typename Base::Substitution_matrix                                                     Substitution_matrix;

      //! \copydoc T_Alignment_engine::Matrix_function
      typedef typename Base::Matrix_function                                                         Matrix_function;

      //! \copydoc T_Alignment_engine::Sequence_length_type
      typedef typename Base::Sequence_length_type                                                    Sequence_length_type;

      //! DDM for computing the dRMSD.
      typedef std::vector<std::vector<FT> >                                                          Distance_difference_matrix;

      //! Data type representing a conformation used in the lRMSD computation (constructor takes (dimension, begin_coordinates, end_coordinates)).
      typedef typename CGAL::Cartesian_d<FT>::Point_d                                                Conformation;
      //! @}
      //! \name Constructors
      //! @{

    public:

      //!Constructor initializing the input structures and possibly the aligner algorithm.
      inline T_Alignment_engine_structures_iterative_identity(const StructureType& struct_1, const StructureType& struct_2, const Aligner_algorithm& aligner = Aligner_algorithm());
          
      //! @}
    
    };//end class T_Alignment_engine_structures_iterative_identity

    //Implementation

    template <class StructureType, class FT, class MolecularDistance>
    T_Alignment_engine_structures_iterative_identity<StructureType, FT, MolecularDistance>::
    T_Alignment_engine_structures_iterative_identity(const StructureType& struct_1, const StructureType& struct_2, const Aligner_algorithm& aligner)
      : Base(struct_1, struct_2, aligner)
    {
    }
      
  }//end namespace CSB
      
}//end namespace SBL

#endif
