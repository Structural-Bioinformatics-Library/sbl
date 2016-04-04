#ifndef _SEQAN_SEQUENCE_ALIGNER_HPP_
#define _SEQAN_SEQUENCE_ALIGNER_HPP_

#include <iostream>
#include <seqan/align.h>
#include <boost/program_options.hpp>

// Extend SeqAn by a user-define scoring matrix.
namespace seqan {

  // We have to create a new specialization of the ScoringMatrix_ class
  // for amino acids.  For this, we first create a new tag.
  struct IdentityMatrix {};

  // Then, we specialize the class ScoringMatrix_
  template <>
  struct ScoringMatrixData_<int, AminoAcid, IdentityMatrix>
  {
    enum
      {
        VALUE_SIZE = ValueSize<AminoAcid>::VALUE,
        TAB_SIZE = VALUE_SIZE * VALUE_SIZE
      };

    // Identity matrix for closely related sequences
    static inline int const * getData()
    {
      static int const _data[TAB_SIZE] =
        {
	  1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 
	  0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 
	  0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 
	  0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 
	  0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 
	  0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 
	  0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 
	  0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 
	  0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 
	  0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 
	  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 
	  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 
	  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 
	  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 
	  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 
	  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 
	  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 
	  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 
	  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 
	  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 
	  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 
	  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 
	  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 
	  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 
	  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 
	  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1 
        };
      return _data;
    }

  };
}  // namespace seqan


template <bool FreeEndsAlignment=true, class ScoringMatrix=seqan::IdentityMatrix>
class Aligner
{

public:

  typedef int TValue;
  typedef seqan::String<char> TSequence;                                      // sequence type
  typedef seqan::StringSet<TSequence> TStringSet;                             // container for strings
  typedef seqan::StringSet<TSequence, seqan::Dependent<> > TDepStringSet;     // dependent string set
  typedef seqan::Graph<seqan::Alignment<TDepStringSet> > TAlignGraph;         // alignment graph
  typedef seqan::Score<TValue, seqan::ScoreMatrix<seqan::AminoAcid, seqan::Default> > TScoringScheme;
  typedef typename std::pair<std::string, std::string> AlignedSequences;      // return type independent of seqan's objects

private:
  bool is_initialized;
  TValue m_gap_open_score, m_gap_extend_score;
  ScoringMatrix m_scoring_matrix;
  TScoringScheme* m_scoring_scheme;
  boost::program_options::options_description options;


private:

  void init(void);
  
public:
  Aligner(TValue gap_open_score_=-10, TValue gap_extend_score_=-0.5):
    m_gap_open_score(gap_open_score_),
    m_gap_extend_score(gap_extend_score_),
    m_scoring_scheme(0),
    options(boost::program_options::options_description("Seqan sequence alignment options"))
  {
    this->options.add_options()

      ("gapopen", 
       boost::program_options::value<TValue>(&this->m_gap_open_score)->default_value(-10),
       "Cost for opening a gap")

      ("gapextend", 
       boost::program_options::value<TValue>(&this->m_gap_extend_score)->default_value(-1),
       "Cost for appending a gap to another gap");
  }

  ~Aligner(void)
  {
    if (this->m_scoring_scheme)
      delete this->m_scoring_scheme;
  }
  
  TValue align(std::string seq1_, std::string seq2_, AlignedSequences &alignment_);
  boost::program_options::options_description& get_options(void){return this->options;}
};


// Implementation

template <bool FreeEndsAlignment, class ScoringMatrix>
typename Aligner<FreeEndsAlignment, ScoringMatrix>::TValue
Aligner<FreeEndsAlignment, ScoringMatrix>::align(std::string seq1_, std::string seq2_,
						 Aligner<FreeEndsAlignment, ScoringMatrix>::AlignedSequences &alignment_)
{
  
  TSequence seq1=seq1_, seq2=seq2_;    // conversion from std::string to seqan::String<char>
  TStringSet sequences;
  seqan::appendValue(sequences, seq1);
  seqan::appendValue(sequences, seq2);
  TAlignGraph alignG(sequences);

  if (!this->m_scoring_scheme)
    {
      this->m_scoring_scheme = new TScoringScheme(this->m_gap_extend_score, this->m_gap_open_score);
      setDefaultScoreMatrix(*(this->m_scoring_scheme), ScoringMatrix());
    }

  // Run the alignment
  Aligner<FreeEndsAlignment, ScoringMatrix>::TValue score = seqan::globalAlignment(alignG, *(this->m_scoring_scheme),
										   seqan::AlignConfig<FreeEndsAlignment,
										   FreeEndsAlignment,
										   FreeEndsAlignment,
										   FreeEndsAlignment>());
  // concatenated aligned sequences from the alignment graph
  seqan::String<char> align;
  seqan::convertAlignment(alignG, align);

  // Conversion to the seqan-inependent return type
  std::stringstream ss1, ss2;
  unsigned align_size = seqan::length(align);
  // first half: first (aligned) sequence, second half: second (aligned) sequence
  unsigned half_size = align_size / 2;

  for (unsigned i = 0; i < align_size; i++)
    {
      if (i < half_size)
	ss1 << align[i];
      else
	ss2 << align[i];
    }
  alignment_= std::make_pair(ss1.str(), ss2.str());
  
  return score;
}

#endif // _SEQAN_SEQUENCE_ALIGNER_HPP_
