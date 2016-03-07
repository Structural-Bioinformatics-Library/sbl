// file Emboss_needle_markx10_alignment_traits.hpp

#ifndef _EMBOSS_NEEDLE_MARKX10_ALIGNMENT_TRAITS_HPP_
#define _EMBOSS_NEEDLE_MARKX10_ALIGNMENT_TRAITS_HPP_
 

#include "Emboss_needle_alignment_wrapper.hpp"
#include "Emboss_needle_markx10_alignment_loader.hpp"

struct Emboss_needle_markx10_alignment_traits
{
  typedef Emboss_needle_alignment_wrapper Alignment_algorithm;
  typedef Emboss_needle_markx10_alignment_loader Alignment_loader;
};

#endif // _EMBOSS_NEEDLE_MARKX10_ALIGNMENT_TRAITS_HPP_
