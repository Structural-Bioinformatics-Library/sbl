#ifndef _SEQAN_SEQUENCE_ALIGNMENT_TRAITS_HPP_
#define _SEQAN_SEQUENCE_ALIGNMENT_TRAITS_HPP_

#include "Seqan_sequence_aligner.hpp"
#include <seqan/align.h>
struct Seqan_sequence_alignment_traits
{
  typedef Aligner<false> Alignment_algorithm;
  // typedef Aligner<true, seqan::Blosum62_> Alignment_algorithm;
  // typedef Emboss_needle_markx10_alignment_loader Alignment_loader;
};

#endif // _SEQAN_SEQUENCE_ALIGNMENT_TRAITS_HPP_
