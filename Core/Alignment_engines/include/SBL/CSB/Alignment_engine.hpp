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
#ifndef _SBL_CSB_ALIGNMENT_ENGINE_HPP_
#define _SBL_CSB_ALIGNMENT_ENGINE_HPP_

/**
   \file Alignment_engine.hpp
   \brief Base engine for making alignments between structures and sequences.
   \author Frederic Cazals and Tom Dreyfus and Simon Marillet and Romain Tetley
   \details
   <b>Namespace</b>: CSB\n

   <b>Dependency level</b>: 0\n
 
   <b>Dependency list</b> : None\n
 
   <b>External Dependency list</b> : None
*/

#ifndef _STL_STACK_
#define _STL_STACK_
#include <stack>
#endif

#ifndef _STL_LIST_
#define _STL_LIST_
#include <list>
#endif

#ifndef _STL_VECTOR_
#define _STL_VECTOR_
#include <vector>
#endif

#ifndef _STL_ASSERT_H_
#define _STL_ASSERT_H_
#include <assert.h>
#endif

#ifndef _STL_MAP_
#define _STL_MAP_
#include <map>
#endif

#ifndef _STDLIB_H_
#define _STDLIB_H_
#include <stdlib.h> 
#endif

#ifndef _BOOST_FUNCTION_HPP_
#define _BOOST_FUNCTION_HPP_
#include<boost/function.hpp>
#endif

namespace SBL
{

  namespace CSB
  {

    //List of classes
    template <class MoleculeType, class AlignerAlgorithm, class FT>
    class T_Alignment_engine;

    //Input : Molecule / Sequence ?
    //Algorithm : where to determine ?
    //Common output : the alignment itself, i.e, the pairs + the correspondency + common statistics (score, similarity, identity)
    //Internal : the Substitution Matrix

    //The sequence alignment will provide algorithm by Seqan (possibly see for other possibilities)
    //Typically, the structural alignment will provide more information.
    
    /**
       \sbl_add_package_main_class{Alignment_engines,
       \class T_Alignment_engine

       \brief Base engine for making alignments between structures and sequences.

       \details 
       
       It provides a generic interface for wrapping existing
       algorithms aligning pairs of sequences or structures. It is
       designed such that it provides all common statistics to both
       type of algorithms. For a data structure that is more specific
       to structural alignments\, see the class T_Alignement_engine_for_structures

       \tparam MoleculeType Representation of a molecule : it requires in particular to define the type Particle_type for the base representation of a particle to align (e.g a residue or a nucleotid)\, the type Particle_rep for indexing the particles in the molecule, and the operator [Particle_rep] for accessing to the corresponding particle of the molecule.

       \tparam AlignerAlgorithm Base functor for the algorithm that makes the alignment between the two input molecules : it requires to define a type Score_type for the score (e.g a double, or a pair of doubles if two scores are required)\, to take two input molecules and an output iterator over pairs of Particle_rep for the output alignment\, and to return the score of the algorithm

       \tparam FT Number type representation used for all statistics except the algorithm score.
       }
    */
    template <class MoleculeType, class AlignerAlgorithm, class FT = double>
    class T_Alignment_engine
    {

      //Types

    public:

      typedef T_Alignment_engine<MoleculeType, AlignerAlgorithm, FT> Self;

      //! Type for a particle (e.g residue or nucleotid)
      typedef typename MoleculeType::Particle_type                   Particle_type;

      //! Representation of a particle for index purposes.
      typedef typename MoleculeType::Particle_rep                    Particle_rep;

      //! Representation of the score of the algorithm.
      typedef typename AlignerAlgorithm::Score_type                  Score_type;

      //! Representation of two aligned particles.
      typedef std::pair<Particle_rep, Particle_rep>                  Aligned_pair;

      //! Representation of an alignment as a sequence of aligned particles.
      typedef std::vector<Aligned_pair>                              Alignment_type;

      //! Representation of the subtitution matrix as a function taking two indices and returning a value.
      typedef boost::function2<FT, int, int>                         Substitution_matrix;

      enum Substitution_matrix_type
	{
	  IDENTITY_RESIDUES_MATRIX,
	  IDENTITY_NUCLEOTIDS_MATRIX,
	  CUSTOM_MATRIX
	};

      //! Representation of the custom subtitution matrix.
      typedef std::vector<std::vector<FT> >                          Custom_substitution_matrix;

      class Custom_matrix_function
      {
	Custom_substitution_matrix* m_matrix;
      public:
	inline Custom_matrix_function(Custom_substitution_matrix& matrix) : m_matrix(&matrix){}
	FT operator()(int i, int j) {assert(i < this->m_matrix->size() && j < (*this->m_matrix)[0].size()); return (*this->m_matrix)[i][j];}
      };
      
      //! @}
      //! \name Attributes
      //! @{

    private:

      //Input

      //! First molecule to align.
      const MoleculeType& m_mol_1;

      //! Second molecule to align.
      const MoleculeType& m_mol_2;

      //Output

      //! Representation of the output alignment as a sequence of pair of indices representing the position of particles in their respective molecule.
      Alignment_type      m_alignment;

      //! Score from the aligner.
      Score_type          m_score;
      
      //Internal
      
      //! Algorithm for the alignment : pointer for possibility to parametrize the algorithm itself.
      AlignerAlgorithm    m_aligner;

      //Analysis

      Substitution_matrix        m_matrix_function;

      Substitution_matrix_type   m_matrix_type;

      Custom_substitution_matrix m_custom_matrix;

      Custom_matrix_function     m_custom_function;
      
      //! @}
      //! \name Constructors
      //! @{

    public:

      //!Constructor initializing the input molecules and possibly the aligner algorithm.
      inline T_Alignment_engine(const MoleculeType& mol_1, const MoleculeType& mol_2, const AlignerAlgorithm& aligner = AlignerAlgorithm());
    
      //! @}
      //! \name Accessors
      //! @{

    public:

      inline const AlignerAlgorithm& get_aligner(void)const;

      inline AlignerAlgorithm& get_aligner(void);

      inline const MoleculeType& get_first_molecule(void)const;

      inline const MoleculeType& get_second_molecule(void)const;
    
      //! @}
      //! \name Algorithm
      //! @{

    public:

      inline void align(void);
    
      //! @}
      //! \name Outputs
      //! @{

    public:

      inline const Score_type& get_score(void)const;

      inline const Alignment_type& get_alignment(void)const;
    
      //! @}
      //! \name Analysis
      //! @{

    public:

      inline void switch_substitution_type(Substitution_matrix_type type);

      inline void set_custom_substitution_matrix(const Custom_substitution_matrix& matrix);

      inline Substitution_matrix& get_substitution_matrix(void);

      inline FT get_substitution_score(int i, int j);

    private:

      inline static FT identity_matrix(int i, int j);

      //! @}
    
    };//end class T_Alignment_engine

    //Implementation
    
    template <class MoleculeType, class AlignerAlgorithm, class FT>
    T_Alignment_engine<MoleculeType, AlignerAlgorithm, FT>::T_Alignment_engine(const MoleculeType& mol_1, const MoleculeType& mol_2, const AlignerAlgorithm& aligner)
      : m_aligner(),
	m_mol_1(mol_1),
	m_mol_2(mol_2),
	m_matrix_function(Self::identity_matrix),
	m_matrix_type(IDENTITY_RESIDUES_MATRIX),
	m_custom_matrix(),
	m_custom_function(this->m_custom_matrix)
    {
    }
    
    template <class MoleculeType, class AlignerAlgorithm, class FT>
    const AlignerAlgorithm&
    T_Alignment_engine<MoleculeType, AlignerAlgorithm, FT>::get_aligner(void)const
    {
      return this->m_aligner;
    }
    
    template <class MoleculeType, class AlignerAlgorithm, class FT>
    AlignerAlgorithm&
    T_Alignment_engine<MoleculeType, AlignerAlgorithm, FT>::get_aligner(void)
    {
      return this->m_aligner;
    }
    
    template <class MoleculeType, class AlignerAlgorithm, class FT>
    const MoleculeType&
    T_Alignment_engine<MoleculeType, AlignerAlgorithm, FT>::get_first_molecule(void)const
    {
      return this->m_mol_1;
    }
    
    template <class MoleculeType, class AlignerAlgorithm, class FT>
    const MoleculeType&
    T_Alignment_engine<MoleculeType, AlignerAlgorithm, FT>::get_second_molecule(void)const
    {
      return this->m_mol_2;
    }
    
    template <class MoleculeType, class AlignerAlgorithm, class FT>
    void
    T_Alignment_engine<MoleculeType, AlignerAlgorithm, FT>::align(void)
    {
      this->m_alignment.empty();
      this->m_score = this->m_aligner(this->m_mol_1, this->m_mol_2, std::back_inserter(this->m_alignment));
    }
    
    template <class MoleculeType, class AlignerAlgorithm, class FT>
    const typename T_Alignment_engine<MoleculeType, AlignerAlgorithm, FT>::Score_type&
    T_Alignment_engine<MoleculeType, AlignerAlgorithm, FT>::get_score(void)const
    {
      return this->m_score;
    }
    
    template <class MoleculeType, class AlignerAlgorithm, class FT>
    const typename T_Alignment_engine<MoleculeType, AlignerAlgorithm, FT>::Alignment_type&
    T_Alignment_engine<MoleculeType, AlignerAlgorithm, FT>::get_alignment(void)const
    {
      return this->m_alignment;
    }
    
    template <class MoleculeType, class AlignerAlgorithm, class FT>
    void
    T_Alignment_engine<MoleculeType, AlignerAlgorithm, FT>::switch_substitution_type(Substitution_matrix_type type)
    {
      this->m_matrix_type = type;
      switch(this->m_matrix_type)
	{
	case IDENTITY_RESIDUES_MATRIX   : this->m_matrix_function = identity_matrix;break;
	case IDENTITY_NUCLEOTIDS_MATRIX : this->m_matrix_function = identity_matrix;break;
	case CUSTOM_MATRIX              : this->m_matrix_function = this->m_custom_function;break;
	default                         : assert(false);
	}
    }
    
    template <class MoleculeType, class AlignerAlgorithm, class FT>
    void
    T_Alignment_engine<MoleculeType, AlignerAlgorithm, FT>::set_custom_substitution_matrix(const Custom_substitution_matrix& custom_matrix)
    {
      this->m_custom_matrix = custom_matrix;
    }
    
    template <class MoleculeType, class AlignerAlgorithm, class FT>
    typename T_Alignment_engine<MoleculeType, AlignerAlgorithm, FT>::Substitution_matrix&
    T_Alignment_engine<MoleculeType, AlignerAlgorithm, FT>::get_substitution_matrix(void)
    {
      return this->m_matrix_function;
    }
    
    template <class MoleculeType, class AlignerAlgorithm, class FT>
    FT
    T_Alignment_engine<MoleculeType, AlignerAlgorithm, FT>::get_substitution_score(int i, int j)
    {
      return this->m_matrix_function(i, j);
    }

    template <class MoleculeType, class AlignerAlgorithm, class FT>
    FT
    T_Alignment_engine<MoleculeType, AlignerAlgorithm, FT>::identity_matrix(int i, int j)
    {
      if(i == j)
	return 1;
      else
	return 0;
    }

      
  }//end namespace CSB
      
}//end namespace SBL

#endif
