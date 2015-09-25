// file Emboss_needle_alignment_wrapper.hpp

#ifndef _EMBOSS_NEEDLE_ALIGNMENT_WRAPPER_HPP_
#define _EMBOSS_NEEDLE_ALIGNMENT_WRAPPER_HPP_

#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <string>

#include <cassert>
#include <cstdlib>

#include <boost/program_options.hpp>

class Emboss_needle_alignment_wrapper
{
 
private:
  boost::program_options::options_description options;
  std::string executable_path, score_matrix_path, output_alignment_file_path;
  std::string tmp_sequence_file_prefix, tmp_sequence_file_extension;
  std::string output_directory;
  float gapopen, gapextend;
  bool verbose;
  

public:
  explicit Emboss_needle_alignment_wrapper(std::string executable_path_ = "",
					   std::string score_matrix_path_ = "default",
					   std::string output_alignment_file_path_ =  "_tmp_align.txt",
					   std::string tmp_sequence_file_prefix_ = "_tmp_sequence_file_", 
					   std::string tmp_sequence_file_extension_ = ".fa",
					   float gapopen_ = 10, float gapextend_ = 0.5,
					   bool verbose_ = false
					   ):
    options(boost::program_options::options_description("Emboss Needle alignment options")),
    executable_path(executable_path_),
    score_matrix_path(score_matrix_path_),
    output_alignment_file_path(output_alignment_file_path_),
    tmp_sequence_file_prefix(tmp_sequence_file_prefix_),
    tmp_sequence_file_extension(tmp_sequence_file_extension_),
    gapopen(gapopen_),
    gapextend(gapextend_),
    verbose(verbose_)
  {
    this->options.add_options()
      ("exec-path,x", 
       boost::program_options::value<std::string>(&this->executable_path),
       "Path to Emboss Needle executable")
      
      ("matrix", 
       boost::program_options::value<std::string>(&this->score_matrix_path),
       "File containing the score matrix to be used (Default will use Needle's default i.e EBLOSUM62)")
    
      ("outfile,o", 
       boost::program_options::value<std::string>(&this->output_alignment_file_path)->default_value("_tmp_align.txt"), 
       "File containing the alignment")
      
      ("gapopen", 
       boost::program_options::value<float>(&this->gapopen)->default_value(10),
       "Cost for opening a gap (Needle's default)")
      
      ("gapextend", 
       boost::program_options::value<float>(&this->gapextend)->default_value(0.5),
       "Cost for appending a gap to another gap (Needle's default)")
      
      ("seq-file-prefix", 
       boost::program_options::value<std::string>(&this->tmp_sequence_file_prefix)->default_value("_tmp_sequence_file"), 
       "Prefix of the temporary files containing the sequences to be aligned")

      ("verbose,v",
       boost::program_options::value<bool>(&this->verbose)->default_value(false)->implicit_value(true),
       "Verbose output");
      
      ("seq-file-ext", 
       boost::program_options::value<std::string>(&this->tmp_sequence_file_extension)->default_value(".fa"), 
       "Extension of the temporary files containing the sequences to be aligned");
      }

  void run_alignment(std::vector<std::string> &sequences);
  void clean_temporary_files(void);
  void set_executable_path(std::string exec_path){this->executable_path = exec_path;}
  
  boost::program_options::options_description& get_options(void){return this->options;}
  std::string get_output_alignment_path(void){return this->output_alignment_file_path;}
};

#endif // _PDB_EMBOSS_NEEDLE_ALIGNMENT_WRAPPER_HPP_
