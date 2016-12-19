#include <iostream>
#include <vector>
#include <fstream>
// #include <algorithm>

#include <cstdlib>
#include <cassert>

#include <boost/algorithm/string.hpp>

#ifndef SBL_CSB_ALIGNMENT_ENGINE_SEQUENCES_SEQAN_HPP
#include <SBL/CSB/Alignment_engine_sequences_seqan.hpp>
#endif

#include "custom_scoring_matrices.hpp"

typedef SBL::CSB::T_Alignment_engine_sequences_seqan<Sequence>  Aligner;

#include <string>
#include <boost/filesystem.hpp>

void str_replace_all(std::string& str, const std::string& from, const std::string& to) {
  if(from.empty())
    return;
  size_t start_pos = 0;
  while((start_pos = str.find(from, start_pos)) != std::string::npos) {
    str.replace(start_pos, from.length(), to);
        start_pos += to.length(); // In case 'to' contains 'from', like replacing 'x' with 'yx'
  }
}

std::string get_file_prefix(std::string fpath)
{
  std::string substr (boost::filesystem::basename(fpath));
  str_replace_all(substr, ".txt", "");
  return substr;
}


// File format:
// header
// 0, c_gene, v_gene, j_gene, size, sequence
// 1, c_gene, v_gene, j_gene, size, sequence
// ...
std::vector<std::vector<std::string> > load_clonotypes(std::string fname1)
{
  std::ifstream ifh(fname1.c_str());
  std::vector<std::vector<std::string> > clonotypes;
  std::string line;
  assert(ifh.is_open() && ifh.good());

  // skip the header
  std::getline(ifh, line);

  while (std::getline(ifh, line)){
    std::vector<std::string> tokens;
    boost::split(tokens, line, boost::is_any_of(" "));
    clonotypes.push_back(tokens);
  }
  ifh.close();
  return clonotypes;
}

double align_and_score_nt(std::string & s1, std::string & s2)
{
  Sequence seq1, seq2;
  seq1.reserve(s1.size());
  seq2.reserve(s2.size());
  for (unsigned i = 0 ; i < s1.size(); i++)
    seq1.push_back(Alignment_item(s1[i]));
  for (unsigned i = 0 ; i < s2.size(); i++)
    seq2.push_back(Alignment_item(s2[i]));
  
  Aligner aligner(seq1, seq2);
  aligner.set_substitution_matrix(nt_scoring_matrix);
  aligner.get_aligner().set_gap_open_score(-2);
  aligner.get_aligner().set_gap_extend_score(-1);
  aligner.align();

  return aligner.get_score();
}


double align_and_score_aa(std::string & s1, std::string & s2)
{
  Sequence seq1, seq2;
  seq1.reserve(s1.size());
  seq2.reserve(s2.size());
  for (unsigned i = 0 ; i < s1.size(); i++)
    seq1.push_back(Alignment_item(s1[i]));
  for (unsigned i = 0 ; i < s2.size(); i++)
    seq2.push_back(Alignment_item(s2[i]));
  
  Aligner aligner(seq1, seq2);
  aligner.set_substitution_matrix(aa_scoring_matrix);
  aligner.get_aligner().set_gap_open_score(-2);
  aligner.get_aligner().set_gap_extend_score(-1);
  aligner.align();
  
  return aligner.get_score();
}
