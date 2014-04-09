#ifndef DEF_PARSING_H
#define DEF_PARSING_H

#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>
#include <fstream>
#include <boost/algorithm/string.hpp>

class Fasta_parser{

private:
  std::string fn;
  std::ifstream fs;

public:
  Fasta_parser(std::string &file_name);
  //Fasta_parser(char *file_name);

  ~Fasta_parser();

  /* Reads a fasta file entry by entry. Fills the std::pair with the
     header and the sequence.  <sra_header> is used for SRA files
     whose header contain several information.
   */
  bool get_next_entry(std::pair<std::string, std::string> &result, bool sra_header = false);

  /* Fills 
   */
  unsigned long int get_all_entries(std::vector< std::pair<std::string, std::string> > &result, bool sra_header = false);

  /* Get the sequence ID from a SRA header.  Headers are formatted as
   follows: 
   SRR017328.2 000463_1049_1253 length=103 
   and we want the middle part: 000463_1049_1253
  */
  std::string get_seq_id_from_SRA_fasta_header(std::string &header);
};

#endif // DEF_PARSING_H
