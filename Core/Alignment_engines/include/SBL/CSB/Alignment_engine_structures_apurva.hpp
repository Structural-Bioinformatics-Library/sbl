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
//                 Simon Marillet
//                 Romain Tetley
// Contact       : sbl-contact@inria.fr
//                
//                
#ifndef _SBL_CSB_ALIGNMENT_ENGINE_STRUCTURES_APURVA_HPP_
#define _SBL_CSB_ALIGNMENT_ENGINE_STRUCTURES_APURVA_HPP_

/**
   \file Alignment_engine_structures_apurva.hpp
   \brief Base engine for making alignments between structures using Apurva.
   \author Frederic Cazals and Tom Dreyfus and Simon Marillet and Romain Tetley
   \details
   <b>Namespace</b>: CSB\n

   <b>Dependency level</b>: 0\n
 
   <b>Dependency list</b> : None\n
 
   <b>External Dependency list</b> : None
*/

#ifndef _SBL_CSB_ALIGNMENT_ENGINE_STRUCTURES_HPP_
#include <SBL/CSB/Alignment_engine_structures.hpp>
#endif


#ifndef _APURVA_APURVA_H_
#define _APURVA_APURVA_H_
#include <Apurva/Apurva.h>
#endif

namespace SBL
{

  namespace CSB
  {

    //List of classes
    template <class MoleculeType>
    class T_Aligner_structure_apurva_wrapper;
    template <class MoleculeType, class FT, class MolecularDistance>
    class T_Alignment_engine_structures_apurva;

    /**
       \sbl_add_package_main_class{Alignment_engine,
       T_Aligner_structure_apurva_wrapper,
       Wrapper of the Apurva algorithm for aligning pairwise structures,

       \details Wrapper of the Apurva algorithm for aligning pairwise structures.

       \tparam MoleculeType Representation of a molecule (structure)
       }
    */
    template <class MoleculeType>
    class T_Aligner_structure_apurva_wrapper
    {

    public:

      typedef T_Aligner_structure_apurva_wrapper<MoleculeType> Self;
      
      typedef double                                           Score_type;

      typedef T_Apurva<MoleculeType>                           Apurva;
      
      //! \name Attributes
      //! @{

    private:

      Apurva m_aligner;
      
      //! @}
      //! \name Functor
      //! @{

    public:

      template <class OutputIterator>
      inline Score_type operator()(const MoleculeType& mol_1, const MoleculeType& mol_2, OutputIterator out);
      
      //! @}

      

    };//end class T_Aligner_structure_apurva_wrapper

    /**
       \sbl_add_package_main_class{Alignment_engines, T_Alignment_engine_structures_apurva,
       Base engine for making alignments between structures using Apurva.,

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
       molecule type requires that its particles define 3D
       coordinates\, i.e the Particle_type defines methods x()\, y()
       and z().

       \tparam MoleculeType Representation of a molecule : it requires in particular to define the type Particle_type for the geometric representation of a particle to align (e.g a residue or a nucleotid with associated 3D coordinates)\, the type Particle_rep for indexing the particles in the molecule\, the method size() to return the length of the sequence\, and the operator [Particle_rep] for accessing to the corresponding particle of the molecule.

       \tparam FT Number type representation used for all statistics except the algorithm score.

       \tparam MolecularDistance Distance functor between two molecular structures (default is lRMSD).
       }
    */
    template <class MoleculeType,
	      class FT = double,
	      class MolecularDistance = T_Least_RMSD_cartesian<typename CGAL::Cartesian_d<FT>::Point_d> >
    class T_Alignment_engine_structures_apurva : public T_Alignment_engine_structures<MoleculeType, T_Aligner_structure_apurva_wrapper<MoleculeType>, FT>
    {

      //Types

    public:

      typedef T_Alignment_engine_structures_apurva<MoleculeType, FT, MolecularDistance> Self;

      typedef T_Aligner_structure_apurva_wrapper<MoleculeType>                          Aligner_algorithm;

      typedef T_Alignment_engine_structures<MoleculeType, Aligner_algorithm, FT>        Base;

      //! \copydoc T_Alignment_engine::Particle_type
      typedef typename Base::Particle_type                                      Particle_type;

      //! \copydoc T_Alignment_engine::Particle_rep
      typedef typename Base::Particle_rep                                       Particle_rep;

      //! \copydoc T_Alignment_engine::Particle_name
      typedef typename Base::Particle_name                                      Particle_name;

      //! \copydoc T_Alignment_engine::Score_type
      typedef typename Base::Score_type                                         Score_type;

      //! \copydoc T_Alignment_engine::Aligned_pair
     typedef typename Base::Aligned_pair                                        Aligned_pair;

      //! \copydoc T_Alignment_engine::Alignment_type
     typedef typename Base::Alignment_type                                      Alignment_type;
      
      //! \copydoc T_Alignment_engine::Substitution_matrix
      typedef typename Base::Substitution_matrix                                Substitution_matrix;

      //! \copydoc T_Alignment_engine::Matrix_function
      typedef typename Base::Matrix_function                                    Matrix_function;

      //! \copydoc T_Alignment_engine::Sequence_length_type
      typedef typename Base::Sequence_length_type                               Sequence_length_type;

      //! DDM for computing the dRMSD.
      typedef std::vector<std::vector<FT> >                                     Distance_difference_matrix;

      //! Data type representing a conformation used in the lRMSD computation (constructor takes (dimension, begin_coordinates, end_coordinates)).
      typedef typename CGAL::Cartesian_d<FT>::Point_d                           Conformation;
      
      //! @}
      //! \name Constructors
      //! @{

    public:

      //!Constructor initializing the input molecules and possibly the aligner algorithm.
      inline T_Alignment_engine_structures_apurva(const MoleculeType& mol_1, const MoleculeType& mol_2, const Aligner_algorithm& aligner = Aligner_algorithm());
          
      //! @}
    
    };//end class T_Alignment_engine_structures_apurva

    //Implementation
    
    template <class MoleculeType>
    template <class OutputIterator>
    typename T_Aligner_structure_apurva_wrapper<MoleculeType>::Score_type
    T_Aligner_structure_apurva_wrapper<MoleculeType>::operator()(const MoleculeType& mol_1, const MoleculeType& mol_2, OutputIterator out)
    {
      std::vector<std::pair<unsigned, unsigned> > alignment;
      Score_type score = 0;
      this->m_aligner.work(mol_1, mol_2, alignment, score, false);
      for(unsigned i = 0; i < alignment.size(); i++)
	*out = std::make_pair(alignment[i].first, alignment[i].second);
      return score;
    }
    
    template <class MoleculeType, class FT, class MolecularDistance>
    T_Alignment_engine_structures_apurva<MoleculeType, FT, MolecularDistance>::
    T_Alignment_engine_structures_apurva(const MoleculeType& mol_1, const MoleculeType& mol_2, const Aligner_algorithm& aligner)
      : Base(mol_1, mol_2, aligner)
    {
    }
      
  }//end namespace CSB
      
}//end namespace SBL

#endif
