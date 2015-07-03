#include "Parsing.hpp"

// Fasta_parser
//i===============================================================================
Fasta_parser::Fasta_parser(std::string &file_name)
{
  this->fn = file_name;
  this->fs.open(this->fn.c_str());
  if (! this->fs.is_open())
    {
      std::cerr << "Fasta_parser: Could not open file \"" 
		<<file_name << "\""<< std::endl;
      exit(EXIT_FAILURE);
    }
}

Fasta_parser::~Fasta_parser()
{
  this->fs.close();
}

std::string Fasta_parser::read_next_header(std::string &line)
{
  std::string header;
  while (!this->fs.eof() && line[0] != '>')
    {
      getline(this->fs, line);
      header = line;
    }
  boost::algorithm::trim(header);
  // next line contains the sequence
  getline(this->fs, line);
  return header;
}

std::string Fasta_parser::read_next_sequence(std::string &line)
{
  std::string seq;
  while (!this->fs.eof() && line.length() > 0 && line[0] != '>')
    {
      boost::algorithm::trim(line);
      boost::algorithm::to_lower(line);
      seq += line;
      getline(this->fs, line);
    }
  return seq;
}

bool Fasta_parser::get_next_entry(std::pair<std::string, std::string> &result, bool sra_header)
{
  static bool start = true;     // first reading?
  static std::string line = ""; // remember the last read line
  std::string header = line, seq = "";
  
  // read the first header
  if (start)
    {
      while(!this->fs.eof() && line.length() == 0)
	{
	  getline(this->fs, line);
	  boost::algorithm::trim(line);
	}
      header = line;
      start = false;
      // next line contains the sequence
      getline(this->fs, line);
    }
  // find a header if it is not already in the current line 
  else
    header = read_next_header(line);
  // get the sequence and stop on blank or header line
  seq = read_next_sequence(line);
    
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

bool Fasta_parser::get_next_entry(std::string &seq)
{
  std::pair<std::string, std::string> entry;
  bool ret;
  ret = this->get_next_entry(entry, false);
  if (!ret)
    return ret;
  seq = entry.second;
  return true;
}

unsigned long int Fasta_parser::get_all_entries(std::vector< std::pair<std::string, std::string> > &result, bool sra_header)
{
  std::pair<std::string, std::string> entry;
  unsigned long int total_length = 0;
  while (this->get_next_entry(entry, sra_header))
    {
      result.push_back(entry);
      total_length += entry.second.length();
    }
  return total_length;
}

unsigned long int Fasta_parser::get_all_entries(std::vector<std::string> &seqs)
{
  std::string seq;
  unsigned long int total_length = 0;
  while (this->get_next_entry(seq))
    {
      seqs.push_back(seq);
      total_length += seq.length();
    }
  return total_length;
}

std::string Fasta_parser::get_seq_id_from_SRA_fasta_header(std::string &header)
{
  std::vector<std::string> result;
  // split with space separators
  boost::split(result, header, boost::is_any_of(" "));
  if (result.size() < 2)
    std::cerr << "Error, badly formatted SRA header:" << std::endl 
	      << "Expected 3 fields separated by spaces, got: \""
	      << header <<"\"" << std::endl;
  // second element (sm: wrongwrongwrongwrongwrong: see test above)
  // return result[1];
  return std::string();
}

// Line_parser
//i===============================================================================
Line_parser::Line_parser(std::string &file_name)
{
  this->fn = file_name;
  this->fs.open(this->fn.c_str());
  if (! this->fs.is_open())
    {
      std::cerr << "Line_parser: Could not open file \"" 
		<<file_name << "\""<< std::endl;
      exit(EXIT_FAILURE);
    }
}

Line_parser::~Line_parser()
{
  this->fs.close();
}

bool Line_parser::get_next_entry(std::string& seq)
{
  std::string line;
  while(!this->fs.eof() && line.length() == 0){
    getline(this->fs, line);
  }
  if (this->fs.eof())
    return false;
  boost::algorithm::trim(line);
  boost::algorithm::to_lower(line);
  seq = line;
  return true;
}

unsigned long int Line_parser::get_all_entries(std::vector<std::string>& seqs)
{
  std::string line;
  unsigned long int total_len = 0;
  while(this->get_next_entry(line))
    {
      seqs.push_back(line);
      total_len += line.size();
    }
  return total_len;
}
