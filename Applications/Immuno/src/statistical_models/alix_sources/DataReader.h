#ifndef __DATAREADER
#define __DATAREADER

#define AA_ALPHABET 1 // 1: all residues, 0: classes

#include <cctype>
#include <cstdlib>
#include <ctime>
#include "Parsing.hpp"

int Aa_to_number(char c);
int Aa_to_class(char c);
bool sequence_ok(std::string seq);

// positional info means that we use an extra symbol to tell when the context is outside 
// of the sequences. This requires an alphabet size increased by 1. By convention , we set
// its numerical representation to 0

template <class Stats>
unsigned int readAndCollect(std::string filename, Stats & sts, unsigned k, bool positional_info){
  if ( AA_ALPHABET && (ALPHABET_CARD != 20) ){
    std::cerr << "Error: ALPHABET_CARD does not agree with complete Aa alphabet size."  
	      << std::endl;
    exit(EXIT_FAILURE);
  }
  else if ( ! AA_ALPHABET && ALPHABET_CARD != 6){
    std::cerr << "Error: ALPHABET_CARD does not agree with class Aa alphabet size."  
	      << std::endl;
	      exit(EXIT_FAILURE);
  }
  
  Line_parser fp(filename);
  // Fasta_parser fp(filename);
  // header of the seq + seq itself
  std::vector<std::string > sequences;
  // std::vector< std::pair<std::string, std::string> > sequences;
  unsigned long n = fp.get_all_entries(sequences);
  unsigned int discarded_sequences = 0;
  set<cxtstring, ltstr> auxSet;

  srand(time(NULL));

  cout << "counting distinct keys (" << n << " in total) ..." << endl;
  unsigned long nkeys = n;
  cout<<"Number of distinct keys : "<< nkeys << endl;
  sts.init(nkeys);//let's create a hash table of this exact size
  
  std::cout << std::endl << "Counting symbols..." << std::endl;
  for (std::vector<std::string>::iterator it = sequences.begin();
       it != sequences.end(); ++it){
  // for (std::vector< std::pair<std::string, std::string> >::iterator it = sequences.begin();
  //     it != sequences.end(); ++it){
    std::string cur_seq = *it;
    // std::string cur_seq = (*it).second;
    if (! sequence_ok(cur_seq)){
      discarded_sequences++;
      std::cout << "Discarded: " + cur_seq << std::endl;
      continue;
    }

    // parse all symbols
    for(int i = 0; i < cur_seq.length(); i++){
      cxtstring c;
      int current;
      if (AA_ALPHABET)
	current  = Aa_to_number(cur_seq[i]);
      else
	current = Aa_to_class(cur_seq[i]);
      if (!positional_info)
	current -= 1;

      // build the size k context
      for(int j = 1; j <= k; j++){
	int s;
	int abs_pos = i - j; 
	if (abs_pos < 0){
	  if (positional_info)
	    s = 0; // "outside of sequence" symbol
	  else
	    s = rand() % ALPHABET_CARD; // random symbol
	}
	else{
	  if (AA_ALPHABET)
	    s = Aa_to_number(cur_seq[abs_pos]);
	  else
	    s = Aa_to_class(cur_seq[abs_pos]);
	  if (!positional_info)
	    s -= 1;
	}// else
	c.set(j - 1, s);
      }
      
      sts.incr(c, current);
    }
  }
  std::cout << "   Done" << std::endl;
  return discarded_sequences;
}

bool sequence_ok(std::string seq){
  for(unsigned int i = 0; i < seq.length(); i++){
    int val = -1;
    if (AA_ALPHABET)
      val = Aa_to_number(seq[i]);
    else
      val = Aa_to_class(seq[i]);
    if (val == -1)
      return false;
  }
    return true;
}

int Aa_to_class(char c){
  char mc = toupper(c);
  // hydrophobic "small"
  if (mc == 'G' || mc == 'A' || mc == 'V' || mc == 'C' ||
      mc == 'L' || mc == 'I' || mc == 'M')
    return 1;
  // hydrophobic large
  if (mc == 'F' || mc == 'Y' || mc == 'W')
    return 2;
  // polar
  if (mc == 'S' || mc == 'T' || mc == 'N' || mc == 'Q')
    return 3;
  // acidic
  if (mc == 'E' || mc == 'D')
    return 4;
  // basic
  if (mc == 'H' || mc == 'K' || mc == 'R')
    return 5;
  // proline
  if (mc == 'P')
    return 6;
  return -1;
  // std::cerr << "Unknown residue: " << c << std::endl; 
  // exit(EXIT_FAILURE);
} 


int Aa_to_number(char c){    
  switch(toupper(c)){
  case 'A': return 1;
  case 'C': return 2;
  case 'D': return 3;
  case 'E': return 4;
  case 'F': return 5;
  case 'G': return 6;
  case 'H': return 7;
  case 'I': return 8;
  case 'K': return 9;
  case 'L': return 10;
  case 'M': return 11;
  case 'N': return 12;
  case 'P': return 13;
  case 'Q': return 14;
  case 'R': return 15;
  case 'S': return 16;
  case 'T': return 17;
  case 'V': return 18;
  case 'W': return 19;
  case 'Y': return 20;
  default: 
    return -1;
    // std::cerr << "Unknown residue: " << c << std::endl; 
    // exit(EXIT_FAILURE);
  }
}

#endif
