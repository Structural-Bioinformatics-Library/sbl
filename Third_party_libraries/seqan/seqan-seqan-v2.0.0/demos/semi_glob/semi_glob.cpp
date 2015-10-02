#include <iostream>
#include <seqan/align.h>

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
	  1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 
	  0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 
	  0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 
	  0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 
	  0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 
	  0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 
	  0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 
	  0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 
	  0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 
	  0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 
	  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 
	  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 
	  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 
	  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 
	  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 
	  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 
	  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 
	  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 
	  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 
	  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 
	  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 
	  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 
	  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 
	  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1,
        };
      return _data;
    }

  };
}


template <class ScoringMatrix=seqan::IdentityMatrix, bool FreeEndsAlignment=true>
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
  TScoringScheme m_base_scoring_scheme;
  seqan::Score<TValue, seqan::ScoreMatrix<seqan::AminoAcid, ScoringMatrix> > m_scoring_scheme;
  
public:
  Aligner(double gap_open_score_, double gap_extend_score_,
	  ScoringMatrix scoring_matrix_=seqan::IdentityMatrix())
  {
    m_base_scoring_scheme = TScoringScheme(gap_open_score_, gap_extend_score_);
    setDefaultScoreMatrix(this->m_base_scoring_scheme, scoring_matrix_);
  }

  TValue align(std::string seq1_, std::string seq2_, AlignedSequences &alignment_);
};

// Implementation

template <class ScoringMatrix, bool FreeEndsAlignment>
typename Aligner<ScoringMatrix, FreeEndsAlignment>::TValue
Aligner<ScoringMatrix, FreeEndsAlignment>::align(std::string seq1_, std::string seq2_,
						 Aligner<ScoringMatrix, FreeEndsAlignment>::AlignedSequences &alignment_)
{
  TSequence seq1=seq1_, seq2=seq2_;    // conversion from std::string  to seqan::String<char>
  TStringSet sequences;
  seqan::appendValue(sequences, seq1);
  seqan::appendValue(sequences, seq2);
  TAlignGraph alignG(sequences);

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

  
int main()
{
  Aligner<>::TValue score;
  Aligner<>::AlignedSequences as;
  Aligner<> aligner(-3, -0.5);
  std::string seq1("atata"), seq2("akkkakkkk");
  score = aligner.align(seq1, seq2, as);

  std::cout << score << std::endl;
  std::cout << as.first << std::endl << as.second << std::endl;
  
  return 0;
}
