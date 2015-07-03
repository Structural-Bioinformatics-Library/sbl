#ifndef DEF_PARSING_H
#define DEF_PARSING_H

#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>
#include <fstream>
#include <boost/algorithm/string.hpp>


/*
 * Reads either fasta files or files containing one sequence per line.
 * All returned sequences are in lower case.
 *
 */

class Sequence_parser
{
private:
  std::string fn;
  std::ifstream fs;

public:
  virtual bool get_next_entry(std::string &seq) = 0;
  virtual unsigned long int get_all_entries(std::vector<std::string> &seqs)= 0;
};


class Fasta_parser: public Sequence_parser
{

private:
  std::string fn;
  std::ifstream fs;

public:
  Fasta_parser(std::string& file_name);
  ~Fasta_parser();

  std::string read_next_header(std::string &line);
  std::string read_next_sequence(std::string &line);
  
  /* 
   * Reads a fasta file entry by entry. Fills the std::pair with the
   * header and the sequence.  <sra_header> is used for SRA files
   * whose header contain several informations. Returns the completion
   * status.
   */
  bool get_next_entry(std::pair<std::string, std::string> &result, bool sra_header = false);

  /* 
   * Similar as above but only returns sequences without header
   */
  bool get_next_entry(std::string &seq);
  
  /* 
   * Fills the data structure in argument with the content of the
   * whole file and returns the number of characters read
   */
  unsigned long int get_all_entries(std::vector< std::pair<std::string, std::string> > &result, bool sra_header = false);

  /* 
   * Similar as above but only returns sequences without header
   */
  unsigned long int get_all_entries(std::vector<std::string> &seqs);
  
  /* 
   * Gets the sequence ID from a SRA header.  Headers are formatted as
   * follows: 
   * SRR017328.2 000463_1049_1253 length=103 
   * and we want the middle part: 
   * 000463_1049_1253
   */
  std::string get_seq_id_from_SRA_fasta_header(std::string &header);
};


class Line_parser: public Sequence_parser
{

private:
  std::string fn;
  std::ifstream fs;

public:
  Line_parser(std::string& filename);
  ~Line_parser();

  /*
   * Reads a file consisting of one sequence per line, one sequence at a time.
   * Returns the completion status.
   */
  bool get_next_entry(std::string& seq);

  /* 
   * Fills the data structure in argument with the content of the whole file
   * and returns the number of characters read
   */
  unsigned long int get_all_entries(std::vector<std::string>& seqs);
};

#endif // DEF_PARSING_H
