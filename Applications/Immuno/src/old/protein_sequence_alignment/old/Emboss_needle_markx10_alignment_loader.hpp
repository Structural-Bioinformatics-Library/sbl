// file Emboss_needle_markx10_alignment_loader.hpp

#ifndef _EMBOSS_NEEDLE_MARKX10_ALIGNMENT_LOADER_HPP_
#define _EMBOSS_NEEDLE_MARKX10_ALIGNMENT_LOADER_HPP_

#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <string>
#include <map>

#include <cassert>
#include <cstdlib>
class Emboss_needle_markx10_alignment_loader
{

private:
  std::string alignment_file_path;
  char gap_symbol;
public:
  Emboss_needle_markx10_alignment_loader(std::string alignment_file_path_ = "_tmp_align.txt",
					 char gap_symbol_ = '-'):
    alignment_file_path(alignment_file_path_),
    gap_symbol(gap_symbol_)
  {}

  void read_alignment_and_statistics(std::pair<std::string, std::string> &aligned_sequences,
				     std::map<std::string, float> &statistics);
  char get_gap_symbol(void){return this->gap_symbol;}
  void set_alignment_file_path(std::string fp){this->alignment_file_path = fp;}
};

#endif // _EMBOSS_NEEDLE_MARKX10_ALIGNMENT_LOADER_HPP_
