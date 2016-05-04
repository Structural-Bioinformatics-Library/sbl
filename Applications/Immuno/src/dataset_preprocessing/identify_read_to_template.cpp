#include <iostream>
#include <string>
#include <cstdlib>
#include <fstream>
#include <boost/algorithm/string.hpp>
#include <boost/unordered_set.hpp>

#include "ssw_cpp.h"
#include "../parsing/Parsing.hpp"

void fill_ids_set(char *file_name, boost::unordered_set<std::string> &ids_set);


/* Reads all templates in memory (assumes there are not too many of
 * them and compares the reads to every template one by one.  Prints
 * the best template for each read along with some stats.  A file
 * contaning the IDs to be processed can be provided, with one ID per
 * line.
 */
int main (int argc, char *argv[])
{
  std::ifstream fs_ids;
  std::pair<std::string, std::string> entry; // fasta entry <header, sequence>
  std::vector< std::pair<std::string, std::string> > templates;
  boost::unordered_set<std::string> ids;
  bool check_ids = false;
  StripedSmithWaterman::Aligner aligner; // Declares a default Aligner
  // TODO: parameters?
  // StripedSmithWaterman::Aligner aligner(1, 1, 2, 1); //match, -mis, -gapopen, -gapext
  StripedSmithWaterman::Filter filter; // Declares a default filter
  StripedSmithWaterman::Alignment alignment; // Declares an alignment that stores the result
  
  if (argc < 3)
    {
      std::cerr << "Usage: " << argv[0] << " reads_file.fasta templates.fasta [IDs_file.txt]" << std::endl;
      exit(EXIT_FAILURE);
    }
  std::string reads_fname(argv[1]);
  std::string templates_fname(argv[2]);
  // Prepare to get the reads
  Fasta_parser parser_reads(reads_fname);
  // Prepare to get the template sequences
  Fasta_parser parser_temp(templates_fname);

  // Contain the ids of reads to be processed. Other will be ignored.
  if (argc == 4)
    {
      fill_ids_set(argv[3], ids);
      check_ids = true;
    }

  //for (boost::unordered_set<std::string>::iterator it = ids.begin(); it != ids.end(); ++it)
  //std::cerr << *it << std::endl;

  // store all templates
  parser_temp.get_all_entries(templates);

  /*
    for (std::vector< std::pair<std::string, std::string> >::iterator it = templates.begin();
    it != templates.end(); ++it)
    std::cout << (*it).first << " -> " << (*it).second << std::endl;

    std::cout << "\n::::::::::::::::::::::::::::::::::::::::::::::::::::::::::\n" << std::endl;
  */

  // take the reads one by one and align them with every template
  while (parser_reads.get_next_entry(entry, true))
    {
      int best_score = 0;
      int second_best_score = 0;
      std::pair<std::string, std::string> best_template, second_best_template;
      std::string query_id = entry.first, query_seq = entry.second;

      // we have a set of IDs but this ID is not in it
      if (check_ids && (ids.find(query_id) == ids.end()))
	continue;
    
      // compare with all templates
      for (std::vector< std::pair<std::string, std::string> >::iterator it = templates.begin();
	   it != templates.end(); ++it)
	{
	  std::string temp_seq = (*it).second; // template sequence
	  aligner.Align(query_seq.c_str(), temp_seq.c_str(), temp_seq.size(), filter, &alignment);
	  if (alignment.sw_score > best_score)
	    {
	      best_score = alignment.sw_score;
	      best_template = *it;
	    }
	  else if (alignment.sw_score > second_best_score){
	    second_best_score = alignment.sw_score;
	    second_best_template = *it;
	    }
	}

      /*
      std::cout << "Query: " << query_id << std::endl;
      // std::cout << query_seq << std::endl;
      std::cout << "Template: " <<  best_template.first << std::endl;
      // std::cout << best_template.second << std::endl;
      std::cout << "Best score (B): " << best_score
		<< "; Second best score (S): " << second_best_score
		<< "; (B - S)/B: " << float(best_score - second_best_score)/best_score
		<< std::endl << std::endl;
      */
      std::cout << query_id << " " << best_template.first << " " << best_score;
      /*
	if (best_score == second_best_score)
	std::cout << second_best_template.first << " " << second_best_score;
      */
      std::cout << std::endl;  

    }

  return 0;  
}

void fill_ids_set(char* file_name, boost::unordered_set<std::string> &ids_set)
{
  std::string line;
  std::ifstream fs_ids;
  fs_ids.open(file_name);

  if (! fs_ids.is_open())
    {
      std::cerr << "Could not open IDs file" << std::endl;
      exit(EXIT_FAILURE);
    }
  // fill the unordered maps with ids. Allows to quickly 
  // check whether a ID is allowed later on.
  while(getline(fs_ids, line))
    {
      boost::algorithm::trim(line);
      ids_set.insert(line);
    }
  fs_ids.close();
}


/* 
// unused but here for reference
void PrintAlignment(const StripedSmithWaterman::Alignment& alignment){
std::cout << "===== SSW result =====" << std::endl;
std::cout << "Best Smith-Waterman score:\t" << alignment.sw_score << std::endl
<< "Next-best Smith-Waterman score:\t" << alignment.sw_score_next_best << std::endl
<< "Reference start:\t" << alignment.ref_begin << std::endl
<< "Reference end:\t" << alignment.ref_end << std::endl
<< "Query start:\t" << alignment.query_begin << std::endl
<< "Query end:\t" << alignment.query_end << std::endl
<< "Next-best reference end:\t" << alignment.ref_end_next_best << std::endl
<< "Number of mismatches:\t" << alignment.mismatches << std::endl
<< "Cigar: " << alignment.cigar_string << std::endl;
std::cout << "======================" << std::endl;
}
*/
