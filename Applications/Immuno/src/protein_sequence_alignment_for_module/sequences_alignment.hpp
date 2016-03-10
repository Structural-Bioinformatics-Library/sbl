#ifndef _SEQUENCES_ALIGNMENT_HPP_
#define _SEQUENCES_ALIGNMENT_HPP_

#include <iostream>
#include <vector>
#include <cstdlib>
#include <cassert>
  
template <class Alignment_traits> 
class T_sequences_alignment{

private:
  typedef typename Alignment_traits::Alignment_algorithm Alignment_algorithm;

private:
  // take care of running and parsing the alignment
  Alignment_algorithm *aligner;
  char gap_symbol;

  std::vector<std::pair<char, char> > alignment; 
  // double match_proportion;
  bool verbose;

public:
  
  T_sequences_alignment(bool verbose_ = false):
    aligner(new Alignment_algorithm),
    gap_symbol(aligner->get_gap_symbol()),
    verbose(verbose_)
  {}
  
  ~T_sequences_alignment(void)
  {
    delete aligner;      
  }
 
  std::pair<std::string, std::string> align(std::string & seq1, std::string & seq2);
  // double get_match_proportion(void){return (match_proportion);}
  Alignment_algorithm get_aligner(void){return *(aligner);}

  // double _get_match_proportion(std::pair<std::string, std::string> & aligned_sequences);
};

// implementation

// internals

/*
template <class Alignment_traits>    
double
T_sequences_alignment<Alignment_traits>::_get_match_proportion(std::pair<std::string, std::string> & aligned_sequences)
{
  unsigned match = 0;
  unsigned mismatch = 0;
  unsigned gmismatch = 0;
  assert(aligned_sequences.first.size() == aligned_sequences.second.size());

  for (unsigned i = 0; i < aligned_sequences.first.size(); i++)
    {
      if (aligned_sequences.first[i] == aligned_sequences.second[i])
	match++;
      else if (aligned_sequences.first[i] == this->gap_symbol || aligned_sequences.second[i] == this->gap_symbol)
	gmismatch++;
      else
      mismatch++;
    }

    unsigned total = match + mismatch + gmismatch;

  return static_cast<double>(match) / total;
}
*/

// public interface

template <class Alignment_traits>
std::pair<std::string, std::string>
T_sequences_alignment<Alignment_traits>::align(std::string & seq1, std::string & seq2)
{
  std::pair<std::string, std::string> aligned_sequences;
  this->aligner->align(seq1, seq2, aligned_sequences);
  // this->match_proportion = this->_get_match_proportion(aligned_sequences);
  return aligned_sequences;
}

#endif // _SEQUENCES_ALIGNMENT_HPP_
