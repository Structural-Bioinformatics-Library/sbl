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

  // Then, we specialize the class ScoringMatrix_.
  template <>
  struct ScoringMatrixData_<double, AminoAcid, IdentityMatrix>
  {
    enum
      {
        VALUE_SIZE = ValueSize<AminoAcid>::VALUE,
        TAB_SIZE = VALUE_SIZE * VALUE_SIZE
      };

    static inline double const * getData()
    {
      static double const _data[TAB_SIZE] =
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
}


template <bool FreeEndsAlignment=true, class ScoringMatrix=seqan::IdentityMatrix>
class Aligner
{

public:

  typedef double TValue;
  typedef seqan::String<char> TSequence;                                      // sequence type
  typedef seqan::StringSet<TSequence> TStringSet;                             // container for strings
  typedef seqan::StringSet<TSequence, seqan::Dependent<> > TDepStringSet;     // dependent string set
  typedef seqan::Graph<seqan::Alignment<TDepStringSet> > TAlignGraph;         // alignment graph
  typedef seqan::Score<TValue, seqan::ScoreMatrix<seqan::AminoAcid, seqan::Default> > TScoringScheme;
  typedef typename std::pair<std::string, std::string> AlignedSequences;      // return type independent of seqan's objects

private:
  bool is_initialized;
  double m_gap_open_score, m_gap_extend_score;
  ScoringMatrix m_scoring_matrix;
  TScoringScheme m_base_scoring_scheme;
  seqan::Score<TValue, seqan::ScoreMatrix<seqan::AminoAcid, ScoringMatrix> > m_scoring_scheme;
  boost::program_options::options_description options;


private:

  void init(void);
  
public:
  Aligner(double gap_open_score_=-10, double gap_extend_score_=-0.5,
	  ScoringMatrix scoring_matrix_= seqan::IdentityMatrix()):
    m_gap_open_score(gap_open_score_),
    m_gap_extend_score(gap_extend_score_),
    m_scoring_matrix(scoring_matrix_),
    options(boost::program_options::options_description("Seqan sequence alignment options"))
  {
    this->options.add_options()

      ("gapopen", 
       boost::program_options::value<double>(&this->m_gap_open_score)->default_value(-10),
       "Cost for opening a gap")

      ("gapextend", 
       boost::program_options::value<double>(&this->m_gap_extend_score)->default_value(-0.5),
       "Cost for appending a gap to another gap");
  }

  TValue align(std::string seq1_, std::string seq2_, AlignedSequences &alignment_);
  boost::program_options::options_description& get_options(void){return this->options;}
};


// Implementation

template <bool FreeEndsAlignment, class ScoringMatrix>
void
Aligner< FreeEndsAlignment, ScoringMatrix>::init(void)
{
  if (! is_initialized)
    {
      this->m_base_scoring_scheme = TScoringScheme(this->m_gap_open_score, this->m_gap_extend_score);
      setDefaultScoreMatrix(this->m_base_scoring_scheme, this->m_scoring_matrix);
    }
}

template <bool FreeEndsAlignment, class ScoringMatrix>
typename Aligner< FreeEndsAlignment, ScoringMatrix>::TValue
Aligner< FreeEndsAlignment, ScoringMatrix>::align(std::string seq1_, std::string seq2_,
						 Aligner< FreeEndsAlignment, ScoringMatrix>::AlignedSequences &alignment_)
{
  
  TSequence seq1=seq1_, seq2=seq2_;    // conversion from std::string  to seqan::String<char>
  TStringSet sequences;
  seqan::appendValue(sequences, seq1);
  seqan::appendValue(sequences, seq2);
  TAlignGraph alignG(sequences);

  init();
  
  // Run the alignment
  TValue score = seqan::globalAlignment(alignG, this->m_scoring_scheme,
					seqan::AlignConfig<FreeEndsAlignment, FreeEndsAlignment,
					FreeEndsAlignment, FreeEndsAlignment>());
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
