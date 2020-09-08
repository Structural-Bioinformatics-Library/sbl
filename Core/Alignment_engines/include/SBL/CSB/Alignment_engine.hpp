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

#ifndef _STL_FSTREAM_
#define _STL_FSTREAM_
#include <fstream> 
#endif

#ifndef _STL_SSTREAM_
#define _STL_SSTREAM_
#include <sstream> 
#endif

#ifndef _STL_IOSTREAM_
#define _STL_IOSTREAM_
#include <iostream> 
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
    template <class SequenceOrStructure, class AlignerAlgorithm, class FT>
    class T_Alignment_engine;

    enum Alignment_substitution_matrix_type
      {
	BLOSUM_30,
	BLOSUM_45,
	BLOSUM_62,
	BLOSUM_80,
	PAM_40,
	PAM_120,
	PAM_200,
	PAM_250,
	VTML_200
      };

  }//end namespace CSB

}//end namespace SBL

namespace std
{
  inline std::istream& operator>>(std::istream& in, SBL::CSB::Alignment_substitution_matrix_type& matrix_type)
  {
    std::string s;
    in >> s;
    if(s.compare("blosum30") == 0)
      matrix_type = SBL::CSB::BLOSUM_30;
    else if(s.compare("blosum45") == 0)
      matrix_type = SBL::CSB::BLOSUM_45;
    else if(s.compare("blosum62") == 0)
      matrix_type = SBL::CSB::BLOSUM_62;
    else if(s.compare("blosum80") == 0)
      matrix_type = SBL::CSB::BLOSUM_80;
    else if(s.compare("pam40") == 0)
      matrix_type = SBL::CSB::PAM_40;
    else if(s.compare("pam120") == 0)
      matrix_type = SBL::CSB::PAM_120;
    else if(s.compare("pam200") == 0)
      matrix_type = SBL::CSB::PAM_200;
    else if(s.compare("pam250") == 0)
      matrix_type = SBL::CSB::PAM_250;
    else if(s.compare("vtml200") == 0)
      matrix_type = SBL::CSB::VTML_200;
    return in;
  }
  inline std::ostream& operator<<(std::ostream& out, const SBL::CSB::Alignment_substitution_matrix_type& matrix_type)
  {
    switch(matrix_type)
      {
      case SBL::CSB::BLOSUM_30 : out << "blosum30"; break;
      case SBL::CSB::BLOSUM_45 : out << "blosum45"; break;
      case SBL::CSB::BLOSUM_62 : out << "blosum62"; break;
      case SBL::CSB::BLOSUM_80 : out << "blosum80"; break;
      case SBL::CSB::PAM_40    : out << "pam40"; break;
      case SBL::CSB::PAM_120   : out << "pam120"; break;
      case SBL::CSB::PAM_200   : out << "pam200"; break;
      case SBL::CSB::PAM_250   : out << "pam250"; break;
      case SBL::CSB::VTML_200  : out << "vtml200"; break;
      }
    return out;
  }
}//end namespace std

namespace SBL
{
  namespace CSB
  {
    
    /**
       \sbl_add_package_main_class{Alignment_engines, T_Alignment_engine,
       Base engine for making alignments between structures and sequences.,
       Base engine for making alignments between structures and sequences
       \details 
       It provides a generic interface for wrapping existing
       algorithms aligning pairs of sequences or structures. It is
       designed such that it provides all common statistics to both
       type of algorithms. For a data structure that is more specific
       to structural alignments\, see the class T_Alignement_engine_for_structures

       \tparam SequenceOrStructure Representation of a sequence or structure (sos) : it requires in particular to define the type Alignment_unit for the base representation of a residue or a nucleotid to align\, the type Alignment_unit_name for the representation of the name of the unit (e.g ALA)\, Alignment_unit_rep for indexing the units in the sos\, the method get_name() to return the name of the unit\, size() to return the length of the sequence\, and the operator [Alignment_unit_rep] for accessing to the corresponding unit of the sos.

       \tparam AlignerAlgorithm Base functor for the algorithm that makes the alignment between the two input sos : it requires to define a type Score_type for the score (e.g a double\, or a pair of doubles if two scores are required)\, to take two input sos and an output iterator over pairs of Alignment_unit_rep for the output alignment\, and to return the score of the algorithm

       \tparam FT Number type representation used for all statistics except the algorithm score.
       }
    */
    template <class SequenceOrStructure, class AlignerAlgorithm, class FT = double>
    class T_Alignment_engine
    {

      //Types

    public:

      typedef T_Alignment_engine<SequenceOrStructure, AlignerAlgorithm, FT> Self;

      //! Type for representing the sequences or the structures to align.      
      typedef SequenceOrStructure                                           Sequence_or_structure;

      //! Core algorithm performing the alignment.
      typedef AlignerAlgorithm                                              Aligner_algorithm;

      //! Type for a unit (e.g residue or nucleotid)
      typedef typename SequenceOrStructure::Alignment_unit                  Alignment_unit;

      //! Representation of the name of a unit.
      typedef typename SequenceOrStructure::Alignment_unit_name             Alignment_unit_name;

      //! Representation of a unit for index purposes.
      typedef typename SequenceOrStructure::Alignment_unit_rep              Alignment_unit_rep;

      //! Representation of the score of the algorithm.
      typedef typename AlignerAlgorithm::Score_type                         Score_type;

      //! Representation of two aligned units.
      typedef std::pair<Alignment_unit_rep, Alignment_unit_rep>             Aligned_pair;

      //! Representation of an alignment as a sequence of aligned units.
      typedef std::vector<Aligned_pair>                                     Alignment_type;

      //! Representation of two unit names.
      typedef std::pair<Alignment_unit_name, Alignment_unit_name>           Name_pair;

      //! Predicate for comparing two pairs whatever the order of Alignment_unit_rep in each pair.
      class Is_lower_name_pair
      {
      public:
        inline bool operator()(const Name_pair& p1, const Name_pair& p2)const
        {
          Name_pair q1 = p1;
          Name_pair q2 = p2;
          if(q1.first > q1.second)
            q1 = std::make_pair(q1.second, q1.first);
          if(q2.first > q2.second)
            q2 = std::make_pair(q2.second, q2.first);
          
          return q1.first < q2.first || (q1.first == q2.first && q1.second < q2.second);
        }
      };
      
      //! Representation of the storage of values of the subtitution matrix.
      typedef std::map<Name_pair, FT, Is_lower_name_pair>  Substitution_matrix;

      //! Functor for the substitution matrix. Is imposed the following properties: (i) symmetry, (ii) undefined values are 0. Thus, it is just enough to specify non null values on only one triangle of the matrix.
      class Matrix_function
      {
      public:
        Substitution_matrix* m_matrix;
        inline Matrix_function(Substitution_matrix& matrix) : m_matrix(&matrix) {}
        FT operator()(const Alignment_unit_name& p, const Alignment_unit_name& q)const
        {
          if(this->m_matrix->empty())
            return (p == q) ? 1 : 0;
          else
            {
              typename Substitution_matrix::const_iterator f = this->m_matrix->find(std::make_pair(p, q));
              return (f == this->m_matrix->end()) ? 0 : f->second;
            }
        }
      };
      
      //! Enum for selecting the length of the sequence to consider when computing the similarity / identity percentages.
      enum Sequence_length_type
        {
          ALIGNMENT_SEQUENCE_LENGTH,
          SMALLEST_SEQUENCE_LENGTH,
          LARGEST_SEQUENCE_LENGTH,
          MEAN_SEQUENCE_LENGTH
        };
      
      friend std::istream& operator>>(std::istream& in, Sequence_length_type& length_type)
      {
        std::string s;
        in >> s;
        if(s.compare("alignment") == 0)
          length_type = ALIGNMENT_SEQUENCE_LENGTH;
        else if(s.compare("smallest") == 0)
          length_type = SMALLEST_SEQUENCE_LENGTH;
        else if(s.compare("largest") == 0)
          length_type = LARGEST_SEQUENCE_LENGTH;
        else if(s.compare("mean") == 0)
          length_type = MEAN_SEQUENCE_LENGTH;
        return in;
      }
      
      friend std::ostream& operator<<(std::ostream& out, const Sequence_length_type& length_type)
      {
        switch(length_type)
          {
          case ALIGNMENT_SEQUENCE_LENGTH : out << "alignment";break;
          case SMALLEST_SEQUENCE_LENGTH : out << "smallest";break;
          case LARGEST_SEQUENCE_LENGTH : out << "largest";break;
          case MEAN_SEQUENCE_LENGTH : out << "mean";break;
          }
        return out;
      }
      
      
      //! \name Attributes
      //! @{

    private:

      //Input

      //! First sos to align.
      const SequenceOrStructure& m_sos_1;

      //! Second sos to align.
      const SequenceOrStructure& m_sos_2;

      //Output

      //! Representation of the output alignment as a sequence of pair of indices representing the position of units in their respective sos.
      Alignment_type      m_alignment;

      //! Score from the aligner.
      Score_type          m_score;

      // Log

      //! For logging purposes (cout by default)
      std::ostream&       m_log;

      //! Verbose level (0 by default)
      unsigned            m_verbose;

      //Internal

      //! Algorithm for the alignment.
      AlignerAlgorithm    m_aligner;

      //Analysis

      Substitution_matrix m_matrix;

      Matrix_function     m_matrix_function;

      //! @}
      //! \name Constructors
      //! @{

    public:

      //!Constructor initializing the input sos and possibly the aligner algorithm.
      inline T_Alignment_engine(const SequenceOrStructure& sos_1, const SequenceOrStructure& sos_2,
                                const AlignerAlgorithm& aligner = AlignerAlgorithm(),
                                std::ostream& log = std::cout, unsigned verbose = 0);

      //! @}
      //! \name Accessors
      //! @{

    public:

      inline const AlignerAlgorithm& get_aligner(void)const;

      inline AlignerAlgorithm& get_aligner(void);

      //! Returns the first sequence or structure of the alignment.
      inline const SequenceOrStructure& get_first_sos(void)const;

      //! Returns the second sequence or structure of the alignment.
      inline const SequenceOrStructure& get_second_sos(void)const;

      //! @}
      //! \name Algorithm
      //! @{

    public:

      inline void align();

      inline void align(unsigned verbose, std::ostream& out);

      //! @}
      //! \name Outputs
      //! @{

    public:

      inline const Score_type& get_score(void)const;

      //XRT: TO ADD ALIGNMENTS VIA TXT FILE
      inline Score_type& get_score(void) {return this->m_score; };

      //to allow loading alignments
      inline Alignment_type& get_alignment(void);

      inline const Alignment_type& get_alignment(void)const;
    
      //! @}
      //! \name Analysis
      //! @{

    public:

      //! The input is a map from pairs of Alignment_unit_name to the associated score. Note that by construction, it is enough to specify non null values on a half of the matrix, diagonal excluded.
      inline void set_substitution_matrix(const Substitution_matrix& matrix);

      //! Loads directly the substitution matrix from a file of the format : Alignment_unit_name Alignment_unit_name Value. If duplicated values, the last one is taken.
      inline void load_substitution_matrix(const std::string& matrix_filename, unsigned nb_units_names);

      //! Set the current matrix as the BLOSUM30 matrix as defined in Seqan 2.0
      inline void set_blosum_30(void);
      //! Set the current matrix as the BLOSUM45 matrix as defined in Seqan 2.0
      inline void set_blosum_45(void);
      //! Set the current matrix as the BLOSUM62 matrix as defined in Seqan 2.0
      inline void set_blosum_62(void);
      //! Set the current matrix as the BLOSUM80 matrix as defined in Seqan 2.0
      inline void set_blosum_80(void);
      //! Set the current matrix as the PAM40 matrix as defined in Seqan 2.0
      inline void set_pam_40(void);
      //! Set the current matrix as the PAM120 matrix as defined in Seqan 2.0
      inline void set_pam_120(void);
      //! Set the current matrix as the PAM200 matrix as defined in Seqan 2.0
      inline void set_pam_200(void);
      //! Set the current matrix as the PAM250 matrix as defined in Seqan 2.0
      inline void set_pam_250(void);
      //! Set the current matrix as the VTML200 matrix as defined in Seqan 2.0
      inline void set_vtml_200(void);
      
      //! Set the current matrix as one of the standard substitution matrices.
      inline void set_standard_substitution_matrix(SBL::CSB::Alignment_substitution_matrix_type matrix_type);

      inline Substitution_matrix& get_substitution_matrix(void);

      inline FT get_substitution_score(const Alignment_unit_name& p, const Alignment_unit_name& q)const;

      inline FT get_identity_percentage(Sequence_length_type type = ALIGNMENT_SEQUENCE_LENGTH)const;
      
      inline FT get_similarity_percentage(Sequence_length_type type = ALIGNMENT_SEQUENCE_LENGTH)const;
      
      inline void statistics(std::ostream& out, Sequence_length_type type)const;

      //! Print the alignment in txt format
      inline void print_txt_alignment(std::ostream& out)const;

      //! Print the alignment as a dot graph.
      inline void print_alignment(std::ostream& out)const;

      //! @}
    
    };//end class T_Alignment_engine

    //Implementation    
    
    template <class SequenceOrStructure, class AlignerAlgorithm, class FT>
    T_Alignment_engine<SequenceOrStructure, AlignerAlgorithm, FT>::T_Alignment_engine(const SequenceOrStructure& sos_1, const SequenceOrStructure& sos_2, const AlignerAlgorithm& aligner, std::ostream& log, unsigned verbose)
      : m_sos_1(sos_1),
        m_sos_2(sos_2),
        m_aligner(aligner),
        m_matrix(),
        m_matrix_function(this->m_matrix),
        m_log(log),
        m_verbose(verbose)
    {
    }
    
    template <class SequenceOrStructure, class AlignerAlgorithm, class FT>
    const AlignerAlgorithm&
    T_Alignment_engine<SequenceOrStructure, AlignerAlgorithm, FT>::get_aligner(void)const
    {
      return this->m_aligner;
    }
    
    template <class SequenceOrStructure, class AlignerAlgorithm, class FT>
    AlignerAlgorithm&
    T_Alignment_engine<SequenceOrStructure, AlignerAlgorithm, FT>::get_aligner(void)
    {
      return this->m_aligner;
    }
    
    template <class SequenceOrStructure, class AlignerAlgorithm, class FT>
    const SequenceOrStructure&
    T_Alignment_engine<SequenceOrStructure, AlignerAlgorithm, FT>::get_first_sos(void)const
    {
      return this->m_sos_1;
    }
    
    template <class SequenceOrStructure, class AlignerAlgorithm, class FT>
    const SequenceOrStructure&
    T_Alignment_engine<SequenceOrStructure, AlignerAlgorithm, FT>::get_second_sos(void)const
    {
      return this->m_sos_2;
    }
    template <class SequenceOrStructure, class AlignerAlgorithm, class FT>
    void
    T_Alignment_engine<SequenceOrStructure, AlignerAlgorithm, FT>::align()
    {
      this->m_alignment.empty();
      this->m_score = this->m_aligner(this->m_sos_1, this->m_sos_2, std::back_inserter(this->m_alignment));
    }

    template <class SequenceOrStructure, class AlignerAlgorithm, class FT>
    void
    T_Alignment_engine<SequenceOrStructure, AlignerAlgorithm, FT>::align(unsigned verbose, std::ostream& out)
    {
      this->m_alignment.empty();
      this->m_score = this->m_aligner(this->m_sos_1, this->m_sos_2, std::back_inserter(this->m_alignment), verbose, out);
    }
    
    template <class SequenceOrStructure, class AlignerAlgorithm, class FT>
    const typename T_Alignment_engine<SequenceOrStructure, AlignerAlgorithm, FT>::Score_type&
    T_Alignment_engine<SequenceOrStructure, AlignerAlgorithm, FT>::get_score(void)const
    {
      return this->m_score;
    }

    template <class SequenceOrStructure, class AlignerAlgorithm, class FT>
    typename T_Alignment_engine<SequenceOrStructure, AlignerAlgorithm, FT>::Alignment_type&
    T_Alignment_engine<SequenceOrStructure, AlignerAlgorithm, FT>::get_alignment(void)
    {
      return this->m_alignment;
    }
    
    template <class SequenceOrStructure, class AlignerAlgorithm, class FT>
    const typename T_Alignment_engine<SequenceOrStructure, AlignerAlgorithm, FT>::Alignment_type&
    T_Alignment_engine<SequenceOrStructure, AlignerAlgorithm, FT>::get_alignment(void)const
    {
      return this->m_alignment;
    }
    
    template <class SequenceOrStructure, class AlignerAlgorithm, class FT>
    void
    T_Alignment_engine<SequenceOrStructure, AlignerAlgorithm, FT>::set_substitution_matrix(const Substitution_matrix& matrix)
    {
      this->m_matrix = matrix;
    }

    template <class SequenceOrStructure, class AlignerAlgorithm, class FT>
    void
    T_Alignment_engine<SequenceOrStructure, AlignerAlgorithm, FT>::
    load_substitution_matrix(const std::string& matrix_filename, unsigned nb_units_names)
    {
      std::ifstream in(matrix_filename.c_str());
      if(!in.is_open())
	return;

      this->m_matrix.clear();
      while(!in.eof())
	{
	  Alignment_unit_name p, q;
	  FT v;
	  in >> p;
	  if(in.eof())
	    continue;
	  in >> q >> v;
	  if(this->m_matrix.find(std::make_pair(p, q)) != this->m_matrix.end())
	    this->m_matrix[std::make_pair(p, q)] = v;
	  else
	    this->m_matrix.insert(std::make_pair(std::make_pair(p, q), v));
	}
      
      unsigned c = nb_units_names*(nb_units_names + 1)/2;
      assert(this->m_matrix.size() == c);
      if(this->m_matrix.size() != c)
	{
	  std::ostringstream oss;
	  oss << "Number of matrix entries does not match number of values : " << this->m_matrix.size() << "/" << c;
	  throw std::invalid_argument(oss.str().c_str());
	}
      in.close();
    }
    template <class SequenceOrStructure, class AlignerAlgorithm, class FT>
    void    
    T_Alignment_engine<SequenceOrStructure, AlignerAlgorithm, FT>::set_blosum_30(void)
    {
      this->m_matrix.clear();
#include "blosum_30.hpp"
    }
    template <class SequenceOrStructure, class AlignerAlgorithm, class FT>
    void    
    T_Alignment_engine<SequenceOrStructure, AlignerAlgorithm, FT>::set_blosum_45(void)
    {
      this->m_matrix.clear();
#include "blosum_45.hpp"
    }
    template <class SequenceOrStructure, class AlignerAlgorithm, class FT>
    void    
    T_Alignment_engine<SequenceOrStructure, AlignerAlgorithm, FT>::set_blosum_62(void)
    {
      this->m_matrix.clear();
#include "blosum_62.hpp"
    }
    template <class SequenceOrStructure, class AlignerAlgorithm, class FT>
    void    
    T_Alignment_engine<SequenceOrStructure, AlignerAlgorithm, FT>::set_blosum_80(void)
    {
      this->m_matrix.clear();
#include "blosum_80.hpp"
    }
    template <class SequenceOrStructure, class AlignerAlgorithm, class FT>
    void    
    T_Alignment_engine<SequenceOrStructure, AlignerAlgorithm, FT>::set_pam_40(void)
    {
      this->m_matrix.clear();
#include "pam_40.hpp"
    }
    template <class SequenceOrStructure, class AlignerAlgorithm, class FT>
    void    
    T_Alignment_engine<SequenceOrStructure, AlignerAlgorithm, FT>::set_pam_120(void)
    {
      this->m_matrix.clear();
#include "pam_120.hpp"
    }
    template <class SequenceOrStructure, class AlignerAlgorithm, class FT>
    void    
    T_Alignment_engine<SequenceOrStructure, AlignerAlgorithm, FT>::set_pam_200(void)
    {
      this->m_matrix.clear();
#include "pam_200.hpp"
    }
    template <class SequenceOrStructure, class AlignerAlgorithm, class FT>
    void    
    T_Alignment_engine<SequenceOrStructure, AlignerAlgorithm, FT>::set_pam_250(void)
    {
      this->m_matrix.clear();
#include "pam_250.hpp"
    }
    template <class SequenceOrStructure, class AlignerAlgorithm, class FT>
    void    
    T_Alignment_engine<SequenceOrStructure, AlignerAlgorithm, FT>::set_vtml_200(void)
    {
      this->m_matrix.clear();
#include "vtml_200.hpp"
    }
    
    template <class SequenceOrStructure, class AlignerAlgorithm, class FT>
    void    
    T_Alignment_engine<SequenceOrStructure, AlignerAlgorithm, FT>::set_standard_substitution_matrix(SBL::CSB::Alignment_substitution_matrix_type matrix_type)
    {
      switch(matrix_type)
	{
	case SBL::CSB::BLOSUM_30 : this->set_blosum_30(); break;
	case SBL::CSB::BLOSUM_45 : this->set_blosum_45(); break;
	case SBL::CSB::BLOSUM_62 : this->set_blosum_62(); break;
	case SBL::CSB::BLOSUM_80 : this->set_blosum_80(); break;
	case SBL::CSB::PAM_40    : this->set_pam_40(); break;
	case SBL::CSB::PAM_120   : this->set_pam_120(); break;
	case SBL::CSB::PAM_200   : this->set_pam_200(); break;
	case SBL::CSB::PAM_250   : this->set_pam_250(); break;
	case SBL::CSB::VTML_200  : this->set_vtml_200(); break;
	}
    }
    
    template <class SequenceOrStructure, class AlignerAlgorithm, class FT>
    typename T_Alignment_engine<SequenceOrStructure, AlignerAlgorithm, FT>::Substitution_matrix&
    T_Alignment_engine<SequenceOrStructure, AlignerAlgorithm, FT>::get_substitution_matrix(void)
    {
      return this->m_matrix_function;
    }
    
    template <class SequenceOrStructure, class AlignerAlgorithm, class FT>
    FT
    T_Alignment_engine<SequenceOrStructure, AlignerAlgorithm, FT>::get_substitution_score(const Alignment_unit_name& p, const Alignment_unit_name& q)const
    {
      return this->m_matrix_function(p, q);
    }
    
    template <class SequenceOrStructure, class AlignerAlgorithm, class FT>
    FT
    T_Alignment_engine<SequenceOrStructure, AlignerAlgorithm, FT>::get_identity_percentage(Sequence_length_type type)const
    {
      FT p = 0;
      for(typename Alignment_type::const_iterator it = this->m_alignment.begin(); it != this->m_alignment.end(); it++)
	{
	  if((*it).first >= 0 &&
	     (*it).second >= 0 &&
	     this->m_sos_1[(*it).first].get_name() == this->m_sos_2[(*it).second].get_name())
	    p += 1;
	}
      
      switch(type)
	{
	case ALIGNMENT_SEQUENCE_LENGTH :  this->m_alignment.empty() ? p = 0 : p /= this->m_alignment.size(); break;
	case SMALLEST_SEQUENCE_LENGTH  : (this->m_sos_1.size() == 0 || this->m_sos_2.size() == 0) ? p = 0 : p /= std::min(this->m_sos_1.size(), this->m_sos_2.size()); break;
	case LARGEST_SEQUENCE_LENGTH   : (this->m_sos_1.size() == 0 && this->m_sos_2.size() == 0) ? p = 0 : p /= std::max(this->m_sos_1.size(), this->m_sos_2.size()); break;
	case MEAN_SEQUENCE_LENGTH      : (this->m_sos_1.size() == 0 && this->m_sos_2.size() == 0) ? p = 0 : p /= (this->m_sos_1.size() + this->m_sos_2.size())/2.; break;
	default                        : assert(false);
	}

      return p;
    }
    
    template <class SequenceOrStructure, class AlignerAlgorithm, class FT>
    FT
    T_Alignment_engine<SequenceOrStructure, AlignerAlgorithm, FT>::get_similarity_percentage(Sequence_length_type type)const
    {
      FT p = 0;
      for(typename Alignment_type::const_iterator it = this->m_alignment.begin(); it != this->m_alignment.end(); it++)
	if((*it).first >= 0 &&
	   (*it).second >= 0 &&
	   this->get_substitution_score(this->m_sos_1[(*it).first].get_name(), this->m_sos_2[(*it).second].get_name()) > 0)
	  p += 1;

      switch(type)
	{
	case ALIGNMENT_SEQUENCE_LENGTH :  this->m_alignment.empty() ? p = 0 : p /= this->m_alignment.size(); break;
	case SMALLEST_SEQUENCE_LENGTH  : (this->m_sos_1.size() == 0 || this->m_sos_2.size() == 0) ? p = 0 : p /= std::min(this->m_sos_1.size(), this->m_sos_2.size()); break;
	case LARGEST_SEQUENCE_LENGTH   : (this->m_sos_1.size() == 0 && this->m_sos_2.size() == 0) ? p = 0 : p /= std::max(this->m_sos_1.size(), this->m_sos_2.size()); break;
	case MEAN_SEQUENCE_LENGTH      : (this->m_sos_1.size() == 0 && this->m_sos_2.size() == 0) ? p = 0 : p /= (this->m_sos_1.size() + this->m_sos_2.size())/2.; break;
	default                        : assert(false);
	}

      return p;
    }
    
    template <class SequenceOrStructure, class AlignerAlgorithm, class FT>
    void
    T_Alignment_engine<SequenceOrStructure, AlignerAlgorithm, FT>::statistics(std::ostream& out, Sequence_length_type type)const
    {
      out << "Alignment length: " << this->get_alignment().size() << std::endl;
      out << "Alignment score : " << this->get_score() << std::endl;
      out << "Alignment identity percentage: " << this->get_identity_percentage() << std::endl;
      out << "Alignment similarity percentage: " << this->get_similarity_percentage() << std::endl;
    }

    template <class SequenceOrStructure, class AlignerAlgorithm, class FT>
    void
    T_Alignment_engine<SequenceOrStructure, AlignerAlgorithm, FT>::print_txt_alignment(std::ostream& out)const
    {
      for(unsigned i = 0; i < this->get_alignment().size(); i++)
        {
          if(this->get_alignment()[i].first < 0 || this->get_alignment()[i].second < 0)
            continue;

          out << this->m_sos_1[this->get_alignment()[i].first].residue_sequence_number()
              << " "
              << this->m_sos_2[this->get_alignment()[i].second].residue_sequence_number()
              << std::endl;
        }
    };

    template <class SequenceOrStructure, class AlignerAlgorithm, class FT>
    void
    T_Alignment_engine<SequenceOrStructure, AlignerAlgorithm, FT>::print_alignment(std::ostream& out)const
    {

      out << "graph Alignment{" << std::endl;
      out << "rankdir=LR;" << std::endl;

      unsigned nb_gaps_1 = 0;
      unsigned nb_gaps_2 = 0;
      for(unsigned i = 0; i < this->get_alignment().size(); i++)
	{
	  if(this->get_alignment()[i].first >= 0)
	    out << "V" << i << "[label=\"" << this->m_sos_1[this->get_alignment()[i].first].get_name() << "\", shape=\"rectangle\", style=\"filled\", fillcolor=\"green\"];" << std::endl;
	  else
	    {
	      nb_gaps_1++;
	      out << "V" << i << "[label=\"-\",shape=\"rectangle\"];" << std::endl;
	    }
	  if(i > 0)
	    out << "V" << (i-1) << " -- V" << i << ";" << std::endl;

	  
	  if(this->get_alignment()[i].second >= 0)
	    out << "U" << i << "[label=\"" << this->m_sos_2[this->get_alignment()[i].second].get_name() << "\", shape=\"rectangle\", style=\"filled\", fillcolor=\"red\"];" << std::endl;
	  else
	    {
	      nb_gaps_2++;
	      out << "U" << i << "[label=\"-\",shape=\"rectangle\"];" << std::endl;
	    }
	  if(i > 0)
	    out << "U" << (i-1) << " -- U" << i << ";" << std::endl;

	  
	  out << "{rank=same; V" << i << "; U" << i << "; V" << i << " -- U" << i << " [style=\"dotted\"];}" << std::endl;
	}
      
      out << "}" << std::endl;

    }

      
  }//end namespace CSB
      
}//end namespace SBL

#endif
