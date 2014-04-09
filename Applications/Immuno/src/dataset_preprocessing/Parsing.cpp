#include "Parsing.h"

Fasta_parser::Fasta_parser(char *file_name){
  this->fn = std::string(file_name);
  this->fs.open(this->fn.c_str());
  if (! this->fs.is_open()){
    std::cerr << "Fasta_parser: Could not open file" << std::endl;
    exit(EXIT_FAILURE);
  }
}

Fasta_parser::Fasta_parser(std::string file_name){
  Fasta_parser(file_name.c_str());
}

Fasta_parser::~Fasta_parser(){
  this->fs.close();
}

bool Fasta_parser::get_next_entry(std::pair<std::string, std::string> &result, bool sra_header){
  static bool start = true;     // first reading?
  static std::string line = ""; // remember the last read line
  std::string header = line, seq = "";
  
  // read first line
  if (start){
    getline(this->fs, line);
    boost::algorithm::trim(line);
    header = line;
    start = false;
    getline(this->fs, line);
    boost::algorithm::trim(line);
  }
  // find a header if it is not the current line 
  else{
    while (!this->fs.eof() && line[0] != '>'){
      getline(this->fs, line);
      boost::algorithm::trim(line);
      header = line;
    }
    getline(this->fs, line);
    boost::algorithm::trim(line);
  }
  // get the sequence and stop on blank or header line
  while (!this->fs.eof() && line.length() > 0 && line[0] != '>'){
    seq += line; 
    getline(this->fs, line);
    boost::algorithm::trim(line);
  }
 
  if (header.length() == 0 || seq.length() == 0)
    return false;
  // extract the sequence ID from the SRA header 
  if (sra_header)
    result.first = get_seq_id_from_SRA_fasta_header(header);
  else
    result.first = header.substr(1);  // remove ">"
  result.second = seq;    
  return true;
}

unsigned long int Fasta_parser::get_all_entries(std::vector< std::pair<std::string, std::string> > &result, bool sra_header){
  std::pair<std::string, std::string> entry;
  unsigned long int total_length = 0;
  while (get_next_entry(entry, sra_header)){
    result.push_back(entry);
    total_length += entry.second.length();
  }
  return total_length;
}

std::string Fasta_parser::get_seq_id_from_SRA_fasta_header(std::string &header){
  std::vector<std::string> result;
  // split with space separators
  boost::split(result, header, boost::is_any_of(" "));
  if (result.size() < 2)
    std::cerr << "Error, badly formatted SRA header:" << std::endl 
	      << "Expected 3 fields separated by spaces, got: \""
	      << header <<"\"" << std::endl;
  // second element
  return result[1];
}

