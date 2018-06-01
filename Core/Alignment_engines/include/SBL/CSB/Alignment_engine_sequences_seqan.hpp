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
#ifndef _SBL_CSB_ALIGNMENT_ENGINE_SEQUENCES_SEQAN_HPP_
#define _SBL_CSB_ALIGNMENT_ENGINE_SEQUENCES_SEQAN_HPP_

/**
   \file Alignment_engine_sequences_seqan.hpp
   \brief Base engine for making alignments between structures and sequences.
   \author Frederic Cazals and Tom Dreyfus and Simon Marillet and Romain Tetley
   \details
   <b>Namespace</b>: CSB\n

   <b>Dependency level</b>: 0\n
 
   <b>Dependency list</b> : None\n
 
   <b>External Dependency list</b> : None
*/

#ifndef _SBL_CSB_ALIGNMENT_ENGINE_HPP_
#include <SBL/CSB/Alignment_engine.hpp>
#endif

#ifndef _SEQAN_ALIGN_H_
#define _SEQAN_ALIGN_H_
#include <seqan/align.h>
#endif

// Extend SeqAn by a user-define scoring matrix.
namespace seqan{

  // We have to create a new specialization of the ScoringMatrix_ class
  // for amino acids.  For this, we first create a new tag.
  struct CustomAminoAcidMatrix {};

  // Then, we specialize the class ScoringMatrix_
  template <>
  struct ScoringMatrixData_<int, AminoAcid, CustomAminoAcidMatrix>
  {
    enum
      {
        VALUE_SIZE = ValueSize<AminoAcid>::VALUE,
        TAB_SIZE = VALUE_SIZE * VALUE_SIZE
      };

    //TODO: we need a way to fill this matrix with the matrix defined in T_Alignment_engine
    
    // Custom matrix
    static inline int * getData();

  };//end struct ScoringMatrixData_

  //Default : return the identity matrix. We now needs to set it as
  //the same as the one defined in Aligner_engine.
  int * ScoringMatrixData_<int, AminoAcid, CustomAminoAcidMatrix>::getData()
  {
    static int _data[TAB_SIZE];
    for(unsigned i = 0;  i < VALUE_SIZE; i++)
      for(unsigned j = 0;  j < VALUE_SIZE; j++)
	if(i == j)
	  _data[i + j*VALUE_SIZE] = 1;
	else if(j + 1 == VALUE_SIZE)
	  _data[i + j*VALUE_SIZE] = -1;
    else
	  _data[i + j*VALUE_SIZE] = 0;	  
    return _data;
  }
  
};//end namespace seqan

namespace SBL
{

  namespace CSB
  {

    //List of classes
    template <class Dummy> class T_Default_amino_acid_seqan_sequence_converter;
    template <class SeqanSequenceConverter,
	      bool FreeEndsAlignment,
	      class ScoreType,
	      class SeqanUnitType,
	      class SeqanCustomMatrix,
	      class SeqanAlgorithm>
    class T_Aligner_sequence_seqan_wrapper;
    template <class SequenceType,
	      class SeqanSequenceConverter,
	      bool FreeEndsAlignment,
	      class ScoreType,
	      class SeqanUnitType,
	      class SeqanCustomMatrix,
	      class SeqanAlgorithm>
    class T_Alignment_engine_sequences_seqan;

    /**
       \sbl_add_package_internal_class{Alignment_engines,
       \class T_Default_amino_acid_seqan_sequence_converter
       \brief Default converter that justs returns the input name as the seqan amino acid name\, and recirpocally.
       }
    */
    template <class Dummy = void>
    class T_Default_amino_acid_seqan_sequence_converter
    {
    public:

      //Default indexing system for Seqan for amino acids
      inline char to_seqan_sequence_unit(unsigned index)const
      {
#if SEQAN_VERSION_MAJOR < 2
	switch(index)
	  {
	  case 0  : return 'A';break;
	  case 1  : return 'R';break;
	  case 2  : return 'N';break;
	  case 3  : return 'D';break;
	  case 4  : return 'C';break;
	  case 5  : return 'Q';break;
	  case 6  : return 'E';break;
	  case 7  : return 'G';break;
	  case 8  : return 'H';break;
	  case 9  : return 'I';break;
	  case 10 : return 'L';break;
	  case 11 : return 'K';break;
	  case 12 : return 'M';break;
	  case 13 : return 'F';break;
	  case 14 : return 'P';break;
	  case 15 : return 'S';break;
	  case 16 : return 'T';break;
	  case 17 : return 'W';break;
	  case 18 : return 'Y';break;
	  case 19 : return 'V';break;
	  case 20 : return 'B';break;
	  case 21 : return 'Z';break;
	  case 22 : return 'X';break;
	  case 23 : return '*';break;
	  default : assert(false);
	  }
#else
	switch(index)
	  {
	  case 0  : return 'A';break;
	  case 1  : return 'B';break;
	  case 2  : return 'C';break;
	  case 3  : return 'D';break;
	  case 4  : return 'E';break;
	  case 5  : return 'F';break;
	  case 6  : return 'G';break;
	  case 7  : return 'H';break;
	  case 8  : return 'I';break;
	  case 9  : return 'J';break;
	  case 10 : return 'K';break;
	  case 11 : return 'L';break;
	  case 12 : return 'M';break;
	  case 13 : return 'N';break;
	  case 14 : return 'O';break;
	  case 15 : return 'P';break;
	  case 16 : return 'Q';break;
	  case 17 : return 'R';break;
	  case 18 : return 'S';break;
	  case 19 : return 'T';break;
	  case 20 : return 'U';break;
	  case 21 : return 'V';break;
	  case 22 : return 'W';break;
	  case 23 : return 'Y';break;
	  case 24 : return 'Z';break;
	  case 25 : return 'X';break;
	  case 26 : return '*';break;
	  default : assert(false);
	  }
#endif
	return ' ';
      }
      inline char to_seqan_sequence_unit(char name)const
      {
	return name;
      }
      inline char to_unit_name(char name)const
      {
	return name;
      }
    };//end class T_Default_amino_acid_seqan_sequence_converter

    /**
       \sbl_add_package_main_class{Alignment_engines,T_Aligner_sequence_seqan_wrapper,
       Wrapper of the Seqan algorithm for aligning pairwise sequences,

       \details 
       It is specialized by default for amino acids with a custom score matrix filled with integers.

       \tparam SeqanSequenceConverter Converter between unit names in a sequence defined in the SBL and a unit of a Seqan sequence. It defines the two methods to_seqan_sequence and to_unit_name.

       \tparam FreeEndsAlignment Seqan parameter (true by default) (see Simon)

       \tparam ScoreType Returned score type (int by default)

       \tparam SeqanUnitType Unit type in Seqan\, that could be amino acid or nucleotid (AminoAcid by default)

       \tparam SeqanCustomMatrix Seqan matrix defined in this header file for adapting the seqan matrix notation to this engine matrix notation (default is custom for amino acids)

       \tparam SeqanAlgorithm Seqan algorithm used to solve the alignments (default is Gotoh)
       }
    */
    template <class SeqanSequenceConverter = T_Default_amino_acid_seqan_sequence_converter<>,
	      bool FreeEndsAlignment = true,
	      class ScoreType = int,
	      class SeqanUnitType = seqan::AminoAcid,
	      class SeqanCustomMatrix = seqan::CustomAminoAcidMatrix,
	      class SeqanAlgorithm = seqan::Gotoh>
    class T_Aligner_sequence_seqan_wrapper
    {

      //Types

    public:

      typedef T_Aligner_sequence_seqan_wrapper<SeqanSequenceConverter,
					       FreeEndsAlignment,
					       ScoreType,
					       SeqanUnitType,
					       SeqanCustomMatrix,
					       SeqanAlgorithm>                   Self;

      //! Scoring matrix in Seqan
      typedef seqan::Score<ScoreType, seqan::ScoreMatrix<SeqanUnitType,
							 SeqanCustomMatrix> >    Scoring_matrix;
      
      typedef typename seqan::Value<Scoring_matrix>::Type                        Score_type;
      
      //! Sequence type
      typedef seqan::String<char>                                                TSequence;

      //! Container for strings
      typedef seqan::StringSet<TSequence> TStringSet;

      //! Dependent string set
      typedef seqan::StringSet<TSequence, seqan::Dependent<> >                   TDepStringSet;

      //! Alignment graph
      typedef seqan::Graph<seqan::Alignment<TDepStringSet> >                     TAlignGraph;

      //! Return type independent of seqan's objects
      typedef typename std::pair<std::string, std::string>                       AlignedSequences;
      
      //! \name Attributes
      //! @{

    private:
      
      char m_gap_symbol;
      
      Score_type m_gap_open_score, m_gap_extend_score;
      
      Scoring_matrix m_scoring_scheme;
      
      //! @}
      //! \name Constructors
      //! @{

    public:
      
      inline T_Aligner_sequence_seqan_wrapper(Score_type gap_open_score = -10, Score_type gap_extend_score = -1);
      
      //! @}
      //! \name Accessors / Modifiers
      //! @{

    public:

      inline char get_gap_symbol(void)const;

      inline void set_gap_symbol(char gap_symbol);

      inline const Score_type& get_gap_open_score(void)const;

      inline void set_gap_open_score(const Score_type& gap_open_score);

      inline const Score_type& get_gap_extend_score(void)const;

      inline void set_gap_extend_score(const Score_type& gap_extend_score);

      inline void set_substitution_score(char x, char y, const Score_type& score);
      
      //! @}
      //! \name Functor
      //! @{

    public:

      template <class SequenceType, class OutputIterator>
      inline Score_type operator()(const SequenceType& seq_1, const SequenceType& seq_2, OutputIterator out);    
      
      //! @}

    };//end class T_Aligner_sequence_seqan_wrapper

    /**
       \sbl_add_package_main_class{Alignment_engines,T_Alignment_engine_sequences_seqan,
       Engine for making alignments between sequences using Seqan.,

       \details 
       
       It provides a generic interface for wrapping existing
       algorithms aligning pairs of sequences or structures. It is
       designed such that it provides all common statistics to both
       type of algorithms. For a data structure that is more specific
       to structural alignments\, see the class T_Alignement_engine_for_structures

       \tparam SequenceType Representation of a sequence : it requires in particular to define the type Alignment_unit for the base representation of a unit to align (e.g a residue or a nucleotid)\, the type Alignment_unit_rep for indexing the units in the sequence\, the method size() to return the length of the sequence\, and the operator [Alignment_unit_rep] for accessing to the corresponding unit of the sequence.

       \tparam SeqanSequenceConverter Converter between unit names in a sequence defined in the SBL and a unit of a Seqan sequence. It defines the two methods to_seqan_sequence and to_unit_name.

       \tparam FreeEndsAlignment Seqan parameter (true by default) (see Simon)

       \tparam ScoreType Returned score type (int by default)

       \tparam SeqanUnitType Unit type in Seqan\, that could be amino acid or nucleotid (AminoAcid by default)

       \tparam SeqanCustomMatrix Seqan matrix defined in this header file for adapting the seqan matrix notation to this engine matrix notation (default is custom for amino acids)

       \tparam SeqanAlgorithm Seqan algorithm used to solve the alignments (default is Gotoh)
       }
    */
    template <class SequenceType,
	      class SeqanSequenceConverter = T_Default_amino_acid_seqan_sequence_converter<>,
	      bool FreeEndsAlignment = true,
	      class ScoreType = int,
	      class SeqanUnitType = seqan::AminoAcid,
	      class SeqanCustomMatrix = seqan::CustomAminoAcidMatrix,
	      class SeqanAlgorithm = seqan::Gotoh>
    class T_Alignment_engine_sequences_seqan :
      public T_Alignment_engine<SequenceType,
				T_Aligner_sequence_seqan_wrapper<SeqanSequenceConverter,
								 FreeEndsAlignment,
								 ScoreType,
								 SeqanUnitType,
								 SeqanCustomMatrix,
								 SeqanAlgorithm>,
				double>
    {
    public:
      typedef T_Alignment_engine_sequences_seqan<SequenceType,
						 SeqanSequenceConverter,
						 FreeEndsAlignment,
						 ScoreType,
						 SeqanUnitType,
						 SeqanCustomMatrix,
						 SeqanAlgorithm>               Self;

      typedef T_Aligner_sequence_seqan_wrapper<SeqanSequenceConverter,
					       FreeEndsAlignment,
					       ScoreType,
					       SeqanUnitType,
					       SeqanCustomMatrix,
					       SeqanAlgorithm>                 Aligner_algorithm;
      
      typedef T_Alignment_engine<SequenceType, Aligner_algorithm, double>         Base;
      
      inline T_Alignment_engine_sequences_seqan(const SequenceType& seq_1, const SequenceType& seq_2, const Aligner_algorithm& aligner = Aligner_algorithm());

    private:

      //! Initialize the substitution matrix of Seqan with the inherited one.
      inline void set_seqan_substitution_matrix(void);

    public:

      //! Overwritten method for setting the seqan substitution matrix before the alignment.
      inline void align(void);

      //!  Overwritten method for checking that all pairs in the matrix are correctly loaded.
      inline void load_seqan_substitution_matrix(const std::string& matrix_filename);
      
    };//end class T_Alignment_engine_sequences_seqan

      //Implementation
      
    template <class SeqanSequenceConverter, bool FreeEndsAlignment, class ScoreType, class SeqanUnitType, class SeqanCustomMatrix, class SeqanAlgorithm>
    T_Aligner_sequence_seqan_wrapper<SeqanSequenceConverter, FreeEndsAlignment, ScoreType, SeqanUnitType, SeqanCustomMatrix, SeqanAlgorithm>::
    T_Aligner_sequence_seqan_wrapper(Score_type gap_open_score, Score_type gap_extend_score)
      : m_gap_symbol('-'),
	m_gap_open_score(gap_open_score),
	m_gap_extend_score(gap_extend_score),
	m_scoring_scheme(this->m_gap_extend_score, this->m_gap_open_score)
    {
      seqan::setScoreGapOpen(  this->m_scoring_scheme, this->m_gap_open_score  );
      seqan::setScoreGapExtend(this->m_scoring_scheme, this->m_gap_extend_score);
    }

    template <class SeqanSequenceConverter, bool FreeEndsAlignment, class ScoreType, class SeqanUnitType, class SeqanCustomMatrix, class SeqanAlgorithm>
    char
    T_Aligner_sequence_seqan_wrapper<SeqanSequenceConverter, FreeEndsAlignment, ScoreType, SeqanUnitType, SeqanCustomMatrix, SeqanAlgorithm>::get_gap_symbol(void)const
    {
      return this->m_gap_symbol;
    }
    
    template <class SeqanSequenceConverter, bool FreeEndsAlignment, class ScoreType, class SeqanUnitType, class SeqanCustomMatrix, class SeqanAlgorithm>
    void
    T_Aligner_sequence_seqan_wrapper<SeqanSequenceConverter, FreeEndsAlignment, ScoreType, SeqanUnitType, SeqanCustomMatrix, SeqanAlgorithm>::set_gap_symbol(char gap_symbol)
    {
      this->m_gap_symbol = gap_symbol;
    }

    template <class SeqanSequenceConverter, bool FreeEndsAlignment, class ScoreType, class SeqanUnitType, class SeqanCustomMatrix, class SeqanAlgorithm>
    const typename T_Aligner_sequence_seqan_wrapper<SeqanSequenceConverter, FreeEndsAlignment, ScoreType, SeqanUnitType, SeqanCustomMatrix, SeqanAlgorithm>::Score_type& 
    T_Aligner_sequence_seqan_wrapper<SeqanSequenceConverter, FreeEndsAlignment, ScoreType, SeqanUnitType, SeqanCustomMatrix, SeqanAlgorithm>::get_gap_open_score(void)const
    {
      return this->m_gap_open_score;
    }

    template <class SeqanSequenceConverter, bool FreeEndsAlignment, class ScoreType, class SeqanUnitType, class SeqanCustomMatrix, class SeqanAlgorithm>
    void
    T_Aligner_sequence_seqan_wrapper<SeqanSequenceConverter, FreeEndsAlignment, ScoreType, SeqanUnitType, SeqanCustomMatrix, SeqanAlgorithm>::set_gap_open_score(const Score_type& gap_open_score)
    {
      this->m_gap_open_score = gap_open_score;
      seqan::setScoreGapOpen(this->m_scoring_scheme, this->m_gap_open_score);
    }

    template <class SeqanSequenceConverter, bool FreeEndsAlignment, class ScoreType, class SeqanUnitType, class SeqanCustomMatrix, class SeqanAlgorithm>
    const typename T_Aligner_sequence_seqan_wrapper<SeqanSequenceConverter, FreeEndsAlignment, ScoreType, SeqanUnitType, SeqanCustomMatrix, SeqanAlgorithm>::Score_type& 
    T_Aligner_sequence_seqan_wrapper<SeqanSequenceConverter, FreeEndsAlignment, ScoreType, SeqanUnitType, SeqanCustomMatrix, SeqanAlgorithm>::get_gap_extend_score(void)const
    {
      return this->m_gap_extend_score;
    }

    template <class SeqanSequenceConverter, bool FreeEndsAlignment, class ScoreType, class SeqanUnitType, class SeqanCustomMatrix, class SeqanAlgorithm>
    void
    T_Aligner_sequence_seqan_wrapper<SeqanSequenceConverter, FreeEndsAlignment, ScoreType, SeqanUnitType, SeqanCustomMatrix, SeqanAlgorithm>::set_gap_extend_score(const Score_type& gap_extend_score)
    {
      this->m_gap_extend_score = gap_extend_score;
      seqan::setScoreGapExtend(this->m_scoring_scheme, this->m_gap_extend_score);
    }

    template <class SeqanSequenceConverter, bool FreeEndsAlignment, class ScoreType, class SeqanUnitType, class SeqanCustomMatrix, class SeqanAlgorithm>
    void
    T_Aligner_sequence_seqan_wrapper<SeqanSequenceConverter, FreeEndsAlignment, ScoreType, SeqanUnitType, SeqanCustomMatrix, SeqanAlgorithm>::set_substitution_score(char x, char y, const Score_type& score)
    {
      seqan::setScore(this->m_scoring_scheme, x, y, score);
    }
    
    template <class SeqanSequenceConverter, bool FreeEndsAlignment, class ScoreType, class SeqanUnitType, class SeqanCustomMatrix, class SeqanAlgorithm>
    template <class SequenceType, class OutputIterator>
    typename T_Aligner_sequence_seqan_wrapper<SeqanSequenceConverter, FreeEndsAlignment, ScoreType, SeqanUnitType, SeqanCustomMatrix, SeqanAlgorithm>::Score_type
    T_Aligner_sequence_seqan_wrapper<SeqanSequenceConverter, FreeEndsAlignment, ScoreType, SeqanUnitType, SeqanCustomMatrix, SeqanAlgorithm>::
    operator()(const SequenceType& seq_1, const SequenceType& seq_2, OutputIterator out)
    {
      TStringSet sequences;
      seqan::resize(sequences, 2);
      seqan::resize(sequences[0],  seq_1.size());
      seqan::resize(sequences[1],  seq_2.size());
      SeqanSequenceConverter convert;
      for(std::size_t i = 0; i < seq_1.size(); i++)
	sequences[0][i] = convert.to_seqan_sequence_unit(seq_1[i].get_name());
	
      for(std::size_t i = 0; i < seq_2.size(); i++)
	sequences[1][i] = convert.to_seqan_sequence_unit(seq_2[i].get_name());
	
  
      TAlignGraph alignG(sequences);
      
      Score_type score = seqan::globalAlignment(alignG,
						this->m_scoring_scheme,
						SeqanAlgorithm());
      
      // concatenated aligned sequences from the alignment graph
      seqan::String<char> align;
      seqan::convertAlignment(alignG, align);

      // Conversion to the seqan-independent return type
      std::size_t align_size = seqan::length(align);
      // first half: first (aligned) sequence, second half: second (aligned) sequence
      std::size_t half_size = align_size / 2;

      unsigned i_1 = 0;
      unsigned i_2 = 0;
      for(std::size_t i = 0; i < half_size; i++)
	{
	  if(align[i+half_size] == '-')
	    {
	      *out = std::make_pair(i_1, -1);
	      i_1++;
	    }
	  else if(align[i] == '-')
	    {
	      *out = std::make_pair(-1, i_2);
	      i_2++;
	    }
	  else
	    {
	      *out = std::make_pair(i_1, i_2);
	      i_1++;
	      i_2++;
	    }
	}
	
      return score;
    }
    
    template <class SequenceType,
	      class SeqanSequenceConverter,
	      bool FreeEndsAlignment,
	      class ScoreType,
	      class SeqanUnitType,
	      class SeqanCustomMatrix, class SeqanAlgorithm>
    T_Alignment_engine_sequences_seqan<SequenceType, SeqanSequenceConverter, FreeEndsAlignment, ScoreType, SeqanUnitType, SeqanCustomMatrix, SeqanAlgorithm>::
    T_Alignment_engine_sequences_seqan(const SequenceType& seq_1, const SequenceType& seq_2, const Aligner_algorithm& aligner)
      : Base(seq_1, seq_2, aligner)
    {
      this->set_seqan_substitution_matrix();
    }   
    
    template <class SequenceType,
	      class SeqanSequenceConverter,
	      bool FreeEndsAlignment,
	      class ScoreType,
	      class SeqanUnitType,
	      class SeqanCustomMatrix, class SeqanAlgorithm>
    void
    T_Alignment_engine_sequences_seqan<SequenceType, SeqanSequenceConverter, FreeEndsAlignment, ScoreType, SeqanUnitType, SeqanCustomMatrix, SeqanAlgorithm>::
    set_seqan_substitution_matrix(void)
    {
      SeqanSequenceConverter convert;
      //The Seqan matrix has a default last row and column for gap
      //penalties that we do not take into account ???.
      for(unsigned i = 0; i < seqan::ValueSize<SeqanUnitType>::VALUE; i++)
       	for(unsigned j = 0; j < seqan::ValueSize<SeqanUnitType>::VALUE; j++)
	  {
	    char x = convert.to_seqan_sequence_unit(i);
	    char y = convert.to_seqan_sequence_unit(j);
	    
	    Base::get_aligner().set_substitution_score
	      (x, y, Base::get_substitution_score(convert.to_unit_name(x),
						  convert.to_unit_name(y)));
	  }

    }
    
    template <class SequenceType,
	      class SeqanSequenceConverter,
	      bool FreeEndsAlignment,
	      class ScoreType,
	      class SeqanUnitType,
	      class SeqanCustomMatrix, class SeqanAlgorithm>
    void
    T_Alignment_engine_sequences_seqan<SequenceType, SeqanSequenceConverter, FreeEndsAlignment, ScoreType, SeqanUnitType, SeqanCustomMatrix, SeqanAlgorithm>::
    align(void)
    {
      this->set_seqan_substitution_matrix();
      Base::align();
    }
    
    template <class SequenceType,
	      class SeqanSequenceConverter,
	      bool FreeEndsAlignment,
	      class ScoreType,
	      class SeqanUnitType,
	      class SeqanCustomMatrix, class SeqanAlgorithm>
    void
    T_Alignment_engine_sequences_seqan<SequenceType, SeqanSequenceConverter, FreeEndsAlignment, ScoreType, SeqanUnitType, SeqanCustomMatrix, SeqanAlgorithm>::
    load_seqan_substitution_matrix(const std::string& matrix_filename)
    {
      Base::load_substitution_matrix(matrix_filename, seqan::ValueSize<SeqanUnitType>::VALUE);
    }
    
  }//end namespace CSB
      
}//end namespace SBL

#endif
